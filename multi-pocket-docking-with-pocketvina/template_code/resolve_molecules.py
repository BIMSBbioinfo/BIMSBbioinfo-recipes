#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import json
import re
import time
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
ALLOWED_ELEMENTS = {"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"}   # elements the docking engine handles in a ligand
MIN_HEAVY_ATOMS = 5                # smaller molecules give unreliable docking scores
MAX_HEAVY_ATOMS = 80               # larger molecules are rarely docked reliably

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "resolve_molecules.log"
MANIFEST_NAME = "resolve_molecules_manifest.json"

ROOT = Path.cwd().resolve()
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL_MOLECULE = "https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json"
USER_AGENT = "Rolv-pocketvina-docking/0.2 research"

LIGANDS_FILE = Path("runs/pocketvina_docking/outputs/ligands.tsv")
SMILES_ONLY_CHARS = set("=#()[]@/\\+%.")   # characters that a drug name rarely has but a SMILES string often has
COLUMNS = ["molecule_name", "smiles", "query_name", "source", "pubchem_cid", "chembl_id", "inchikey", "title",
           "rdkit_formula", "rdkit_mw", "rdkit_logp", "rdkit_tpsa", "rdkit_n_heavy", "rdkit_hbd", "rdkit_hba"]


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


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


def sanitize_name(name: str) -> str:
    text = re.sub(r"[^A-Za-z0-9]+", "_", str(name).strip())
    text = re.sub(r"_+", "_", text).strip("_")
    return (text or "MOL").upper()


def _cache_name(prefix: str, payload: dict) -> str:
    blob = json.dumps(payload, sort_keys=True, default=str)
    digest = hashlib.sha1(blob.encode("utf-8")).hexdigest()[:20]
    return f"{prefix}_{digest}.json"


class HttpCache:
    def __init__(self, cache_dir: Path, pause: float = 0.25):
        self.cache_dir = ensure_dir(cache_dir)
        self.pause = pause
        self.session = requests.Session()
        self.session.headers.update(
            {
                "User-Agent": USER_AGENT,
                "Accept": "application/json",
            }
        )

    def cached(self, prefix: str, payload: dict, fetch):
        cache_file = self.cache_dir / _cache_name(prefix, payload)
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        data = fetch()
        cache_file.write_text(json.dumps(data, default=str), encoding="utf-8")
        time.sleep(self.pause)
        return data

    def get_json(self, url: str, params: dict | None = None, prefix: str = "get") -> dict | list:
        def fetch():
            for attempt in range(6):
                try:
                    resp = self.session.get(url, params=params, timeout=120)
                except requests.RequestException:
                    time.sleep(1.5 * (attempt + 1))
                    continue

                if resp.status_code in {429, 202} or resp.status_code >= 500:
                    time.sleep(1.5 * (attempt + 1))
                    continue
                if resp.status_code == 404:
                    return {}

                resp.raise_for_status()
                if not resp.content:
                    return {}

                try:
                    return resp.json()
                except json.JSONDecodeError:
                    return {"_text": resp.text}

            return {}

        return self.cached(prefix, {"u": url, "p": params or {}}, fetch)


def mol_from_smiles(smiles: str | None) -> Chem.Mol | None:
    if not smiles or not str(smiles).strip():
        return None

    mol = Chem.MolFromSmiles(str(smiles).strip())
    if mol is None:
        return None

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None

    return mol


def canonical_smiles(smiles: str | None) -> str | None:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None

    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if frags:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())

    return Chem.MolToSmiles(mol, canonical=True)


def rdkit_properties(smiles: str | None) -> dict:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return {}

    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": round(Descriptors.MolWt(mol), 1),
        "logp": round(Crippen.MolLogP(mol), 2),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "n_heavy": int(mol.GetNumHeavyAtoms()),
        "hbd": int(rdMolDescriptors.CalcNumHBD(mol)),
        "hba": int(rdMolDescriptors.CalcNumHBA(mol)),
    }


def pubchem_by_cid(http: HttpCache, cid: int) -> dict:
    props = "CanonicalSMILES,IsomericSMILES,InChIKey,MolecularWeight,XLogP,Title"
    data = http.get_json(
        f"{PUG}/compound/cid/{int(cid)}/property/{props}/JSON",
        prefix="pc_cid",
    )
    rows = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
    return rows[0] if rows else {}


def _as_candidates(raw) -> list[dict]:
    out = []

    for item in raw or []:
        if isinstance(item, str):
            text = item.strip()
            if text:
                out.append({"name": text, "smiles": None, "id": None})
        elif isinstance(item, dict):
            name = item.get("name") or item.get("id") or item.get("chembl_id") or item.get("cid") or "mol"
            out.append(
                {
                    "name": str(name),
                    "smiles": item.get("smiles"),
                    "id": item.get("id") or item.get("chembl_id") or item.get("pubchem_cid") or item.get("cid"),
                }
            )
        else:
            raise TypeError(f"bad candidate: {item!r}")

    return out


def pubchem_by_name(http: "HttpCache", name: str) -> dict:
    props = "CanonicalSMILES,IsomericSMILES,InChIKey,MolecularWeight,XLogP,Title"
    url = f"{PUG}/compound/name/{quote(name.strip(), safe='')}/property/{props}/JSON"
    data = http.get_json(url, prefix="pc_name")
    rows = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
    return rows[0] if rows else {}


def chembl_by_id(http: "HttpCache", chembl_id: str) -> dict:
    data = http.get_json(CHEMBL_MOLECULE.format(chembl_id=chembl_id), prefix="chembl_mol")
    structures = (data or {}).get("molecule_structures") or {}
    return {"smiles": structures.get("canonical_smiles"), "inchikey": structures.get("standard_inchi_key"),
            "title": (data or {}).get("pref_name")} if structures else {}


def read_molecule_file(path_text: str | None) -> list[dict]:
    """Molecules of a CSV or TSV file with the columns name, smiles, chembl_id and pubchem_cid (any of them)."""
    if not path_text:
        return []
    path = resolve_path(path_text)
    if not path.exists():
        raise RuntimeError(f"molecule file does not exist: {path_text}")
    sep = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    rows = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter=sep):
            low = {str(k).strip().lower(): (v or "").strip() for k, v in row.items() if k}
            name = next((low[k] for k in ("name", "molecule_name", "compound", "query_name") if low.get(k)), "")
            ident = next((low[k] for k in ("chembl_id", "pubchem_cid", "cid", "id") if low.get(k)), "")
            smiles = next((low[k] for k in ("smiles", "canonical_smiles", "isomeric_smiles") if low.get(k)), "")
            if not (name or ident or smiles):
                continue
            rows.append({"name": name or ident or "", "smiles": smiles or None, "id": ident or None})
    if not rows:
        raise RuntimeError(f"molecule file {path_text} has no molecules (columns name, smiles, chembl_id or pubchem_cid)")
    return rows


def classify(cand: dict) -> tuple[str, str]:
    """What kind of identifier a molecule is: smiles, cid (PubChem), chembl or name."""
    name = str(cand.get("name") or "").strip()
    ident = str(cand.get("id") or "").strip()
    if cand.get("smiles"):
        return "smiles", str(cand["smiles"]).strip()
    for text in (ident, name):
        if text.isdigit():
            return "cid", text
        if re.fullmatch(r"CHEMBL\d+", text, re.I):
            return "chembl", text.upper()
    if " " not in name and any(ch in SMILES_ONLY_CHARS for ch in name) and mol_from_smiles(name) is not None:
        return "smiles", name
    return "name", name


def lookup(function, *args) -> dict:
    """A PubChem or ChEMBL answer; an HTTP error about the identifier itself (such as a number too large to be an ID) means not found."""
    try:
        return function(*args)
    except requests.HTTPError:
        return {}


def resolve_one(http: "HttpCache", cand: dict, index: int) -> dict:
    kind, value = classify(cand)
    rec = {"query_name": str(cand.get("name") or value), "source": None, "smiles": None, "pubchem_cid": None,
           "chembl_id": None, "inchikey": None, "title": None, "kind": kind}
    hit: dict = {}

    if kind == "smiles":
        rec["smiles"] = canonical_smiles(value)
        rec["source"] = "input_smiles"
        if not rec["smiles"]:
            raise RuntimeError(f"'{value}' is not a valid SMILES string")
    elif kind == "cid":
        hit = lookup(pubchem_by_cid, http, int(value))
        rec["source"] = "pubchem_cid"
    elif kind == "chembl":
        info = lookup(chembl_by_id, http, value)
        rec["chembl_id"] = value
        if info.get("smiles"):
            rec.update(smiles=canonical_smiles(info["smiles"]), inchikey=info.get("inchikey"), title=info.get("title"), source="chembl_id")
        else:
            hit = lookup(pubchem_by_name, http, value)
            rec["source"] = "pubchem_name"
    else:
        hit = lookup(pubchem_by_name, http, value)
        rec["source"] = "pubchem_name"
        if not hit and mol_from_smiles(value) is not None:
            rec["smiles"] = canonical_smiles(value)
            rec["source"] = "input_smiles"

    if hit:
        rec["smiles"] = canonical_smiles(hit.get("SMILES") or hit.get("IsomericSMILES") or hit.get("CanonicalSMILES")
                                         or hit.get("ConnectivitySMILES"))
        rec["inchikey"] = hit.get("InChIKey")
        rec["pubchem_cid"] = hit.get("CID")
        rec["title"] = hit.get("Title")
    if not rec["smiles"]:
        raise RuntimeError(f"'{rec['query_name']}' was not found ({kind}); check the spelling, or give a PubChem or ChEMBL ID or a SMILES string")

    # the name of the molecule in the docking tables
    if cand.get("name") and kind in ("name", "smiles") and not (kind == "smiles" and cand["name"] == value):
        base = sanitize_name(cand["name"])
    elif kind == "smiles":
        base = f"MOL{index}"
    elif kind == "cid":
        base = sanitize_name(rec["title"]) if rec.get("title") else f"CID{value}"
    else:
        base = sanitize_name(rec["title"]) if (kind == "chembl" and rec.get("title")) else sanitize_name(rec["query_name"])
    rec["molecule_name"] = base
    rec.update({f"rdkit_{key}": val for key, val in rdkit_properties(rec["smiles"]).items()})
    return rec


def elements_of(smiles: str) -> set[str]:
    mol = mol_from_smiles(smiles)
    return {atom.GetSymbol() for atom in mol.GetAtoms()} if mol is not None else set()


def run_resolve(messages: list[str], warnings: list[str], errors: list[str]) -> list[dict]:
    cfg = load_config(CONFIG_NAME)
    http = HttpCache(cfg_path(cfg, "cache_dir"))
    out_dir = cfg_path(cfg, "output_dir")

    items = _as_candidates(cfg.get("molecules")) + read_molecule_file(cfg.get("molecule_file"))
    if not items:
        raise RuntimeError("no molecules were provided")
    note(messages, f"Molecule queries: {len(items)}")

    records, seen_keys, used_names = [], {}, set()
    for i, cand in enumerate(items, start=1):
        try:
            rec = resolve_one(http, cand, i)
        except Exception as exc:
            errors.append(f"{cand.get('name') or cand.get('id') or i}: {exc}")
            continue
        key = rec["smiles"]   # canonical SMILES of the largest fragment; the same molecule from different identifiers matches
        if key in seen_keys:
            warnings.append(f"'{rec['query_name']}' is the same molecule as '{seen_keys[key]}'; it is docked once.")
            continue
        seen_keys[key] = rec["query_name"]
        name, n = rec["molecule_name"], 2
        while name in used_names:
            name = f"{rec['molecule_name']}_{n}"
            n += 1
        rec["molecule_name"] = name
        used_names.add(name)

        n_heavy = rec.get("rdkit_n_heavy")
        if n_heavy is not None and n_heavy < MIN_HEAVY_ATOMS:
            warnings.append(f"{name}: only {n_heavy} heavy atoms; docking scores of very small molecules are unreliable.")
        if n_heavy is not None and n_heavy > MAX_HEAVY_ATOMS:
            warnings.append(f"{name}: {n_heavy} heavy atoms; very large molecules are rarely docked reliably.")
        odd = sorted(elements_of(rec["smiles"]) - ALLOWED_ELEMENTS)
        if odd:
            warnings.append(f"{name}: contains {', '.join(odd)}, which the docking engine does not support; this molecule may fail.")
        records.append(rec)
        note(messages, f"{i}/{len(items)} {name}: {rec['source']}, {rec.get('rdkit_mw', '?')} Da, {n_heavy if n_heavy is not None else '?'} heavy atoms")

    if records and not errors:
        with LIGANDS_FILE.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(records)
        note(messages, f"Wrote {LIGANDS_FILE}")
    return records


def finish(status: str, records: list[dict], warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Resolve Molecules node complete.", f"Status: {status}", f"Molecules resolved: {len(records)}"]
    sources: dict[str, int] = {}
    for rec in records:
        sources[rec["source"]] = sources.get(rec["source"], 0) + 1
    if sources:
        lines.append("Sources: " + ", ".join(f"{k} {v}" for k, v in sources.items()))
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: ligands.tsv, resolve_molecules_manifest.json, resolve_molecules.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME,
                               "artifacts": [file_info(LIGANDS_FILE)]})
    if status != "PASS":
        raise SystemExit("Molecule resolution failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing required config file: {CONFIG_NAME}. Run the Validate Parameters node first.")
        finish("FAIL", [], warnings, errors, messages)
    records: list[dict] = []
    try:
        records = run_resolve(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    if not errors and not LIGANDS_FILE.exists():
        errors.append(f"Missing expected output: {LIGANDS_FILE}")
    finish("FAIL" if errors else "PASS", records, warnings, errors, messages)


if __name__ == "__main__":
    main()