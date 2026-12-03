#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import re
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
import requests
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

TARGET_CONFIG_NAME = "target_lookup.yaml"
LOG_NAME = "target_to_compound.log"
MANIFEST_NAME = "target_to_compound_manifest.json"

ROOT = Path.cwd().resolve()
DEFAULT_API = "https://www.ebi.ac.uk/chembl/api/data"

NON_BINDER_PREFIXES = (
    "not active",
    "inactive",
    "no activity",
    "not determined",
    "not evaluated",
    "inconclusive",
)

EXCLUDED_DOCUMENT_CHEMBL_IDS = {"CHEMBL4808148"}

PREFERRED_TYPES = ("IC50", "Ki", "Kd", "EC50", "XC50", "AC50", "Potency")
TYPE_WEIGHT = {
    "KI": 1.00,
    "KD": 1.00,
    "IC50": 0.95,
    "EC50": 0.80,
    "XC50": 0.80,
    "AC50": 0.75,
    "POTENCY": 0.55,
}

SKIP_TARGET_NAMES = {"unchecked", "unspecified", "not determined"}

EXPECTED_OUTPUTS = [
    Path("runs/target_lookup/outputs/ranked_compounds.tsv"),
    Path("runs/target_lookup/outputs/ranked_compounds_top.tsv"),
    Path("runs/target_lookup/outputs/run_summary.json"),
    Path("runs/target_lookup/outputs/target_resolution.json"),
    Path("runs/target_lookup/outputs/structures_top.json"),
]

EXPECTED_FIGURES = [
    Path("runs/target_lookup/figures/pchembl_distribution.png"),
    Path("runs/target_lookup/figures/pchembl_distribution.svg"),
]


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


def count_tsv_rows(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open("r", encoding="utf-8") as handle:
        line_count = sum(1 for _ in handle)
    return max(line_count - 1, 0)


def fail(errors: list[str], warnings: list[str]) -> None:
    log_lines = [
        "Rank Target Compounds node complete.",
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
    raise SystemExit("Target compound ranking failed.")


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


def _cache_name(prefix: str, payload: dict) -> str:
    blob = json.dumps(payload, sort_keys=True, default=str)
    digest = hashlib.sha1(blob.encode("utf-8")).hexdigest()[:20]
    return f"{prefix}_{digest}.json"


def is_non_binder(act: dict) -> bool:
    rel = (act.get("standard_relation") or "=").strip()
    if rel in {">", ">="}:
        return True
    comment = (act.get("activity_comment") or "").strip().lower()
    return bool(comment and any(comment.startswith(p) for p in NON_BINDER_PREFIXES))


def doc_excluded(act: dict) -> bool:
    doc = (act.get("document_chembl_id") or "").upper()
    return doc in EXCLUDED_DOCUMENT_CHEMBL_IDS


class ChemblClient:
    def __init__(self, cache_dir: Path, api_base: str = DEFAULT_API, pause: float = 0.2):
        self.api_base = api_base.rstrip("/")
        self.cache_dir = ensure_dir(cache_dir)
        self.pause = pause
        self.session = requests.Session()
        self.session.headers.update(
            {
                "Accept": "application/json",
                "User-Agent": "Rolv-target-chembl-lookup/0.1 research",
            }
        )

    def _get(self, url: str, params: dict | None = None) -> dict:
        last_error = None
        for attempt in range(6):
            try:
                resp = self.session.get(url, params=params, timeout=120)
            except requests.RequestException as exc:
                last_error = exc
                time.sleep(1.5 * (attempt + 1))
                continue

            if resp.status_code == 429:
                time.sleep(2 ** attempt)
                continue
            if resp.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue

            resp.raise_for_status()
            if not resp.content:
                return {}
            return resp.json()

        if last_error:
            raise RuntimeError(f"ChEMBL request failed: {last_error}")
        raise RuntimeError(f"ChEMBL request failed: {url}")

    def _load_or_fetch_pages(
        self,
        endpoint: str,
        params: dict,
        list_key: str,
        max_rows: int | None = None,
    ) -> list[dict]:
        cache_file = self.cache_dir / _cache_name(
            "chembl", {"e": endpoint, "p": params, "k": list_key, "m": max_rows}
        )
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        rows: list[dict] = []
        offset = 0
        limit = int(params.get("limit", 1000))
        base_params = {k: v for k, v in params.items() if k not in {"limit", "offset"}}

        while True:
            page_params = {**base_params, "limit": limit, "offset": offset}
            data = self._get(f"{self.api_base}/{endpoint.lstrip('/')}", page_params)
            chunk = data.get(list_key) or []
            rows.extend(chunk)

            if max_rows is not None and len(rows) >= max_rows:
                rows = rows[:max_rows]
                break

            meta = data.get("page_meta") or {}
            if not meta.get("next") or not chunk:
                break

            offset += limit
            time.sleep(self.pause)

        cache_file.write_text(json.dumps(rows), encoding="utf-8")
        return rows

    def _load_or_fetch_one(self, endpoint: str, params: dict | None = None) -> dict:
        params = params or {}
        cache_file = self.cache_dir / _cache_name("chembl1", {"e": endpoint, "p": params})
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        data = self._get(f"{self.api_base}/{endpoint.lstrip('/')}", params)
        cache_file.write_text(json.dumps(data), encoding="utf-8")
        time.sleep(self.pause)
        return data

    def search_targets(self, query: str) -> list[dict]:
        data = self._load_or_fetch_one("target/search.json", {"q": query, "limit": 25})
        return data.get("targets") or []

    def get_target(self, target_chembl_id: str) -> dict:
        return self._load_or_fetch_one(f"target/{target_chembl_id}.json")

    def resolve_target(self, name: str, species: str, target_type: str = "SINGLE PROTEIN") -> dict:
        hits = self.search_targets(name)
        species_l = species.lower()
        type_l = target_type.lower()
        name_u = name.strip().upper()

        def score(hit: dict) -> tuple:
            organism = hit.get("organism") or ""
            ttype = hit.get("target_type") or ""
            pref = hit.get("pref_name") or ""
            pref_u = pref.upper()
            return (
                int(organism.lower() == species_l),
                int(ttype.lower() == type_l),
                int(pref_u == name_u or pref_u.startswith(name_u + " ")),
                int(name_u in pref_u),
                float(hit.get("score") or 0),
            )

        ranked = sorted(hits, key=score, reverse=True)
        chosen = None

        for hit in ranked:
            if (hit.get("organism") or "").lower() != species_l:
                continue
            if target_type and (hit.get("target_type") or "").upper() != target_type.upper():
                continue
            chosen = hit
            break

        if chosen is None and ranked:
            chosen = ranked[0]
        if not chosen:
            raise RuntimeError(f"No ChEMBL target for {name!r} ({species})")

        detail = self.get_target(chosen["target_chembl_id"])
        components = detail.get("target_components") or chosen.get("target_components") or []

        uniprot = None
        gene_symbol = None
        for comp in components:
            acc = comp.get("accession")
            if acc and not uniprot:
                uniprot = acc
            for syn in comp.get("target_component_synonyms") or []:
                if (syn.get("syn_type") or "").upper() == "GENE_SYMBOL":
                    gene_symbol = syn.get("component_synonym")
                    break

        return {
            "query": name,
            "species": species,
            "target_chembl_id": chosen.get("target_chembl_id"),
            "pref_name": detail.get("pref_name") or chosen.get("pref_name"),
            "target_type": detail.get("target_type") or chosen.get("target_type"),
            "organism": detail.get("organism") or chosen.get("organism"),
            "uniprot": uniprot,
            "gene_symbol": gene_symbol,
            "n_search_hits": len(hits),
            "alternatives": [
                {
                    "target_chembl_id": h.get("target_chembl_id"),
                    "pref_name": h.get("pref_name"),
                    "target_type": h.get("target_type"),
                    "organism": h.get("organism"),
                    "score": h.get("score"),
                }
                for h in ranked[:8]
            ],
        }

    def fetch_activities(self, params: dict, max_rows: int | None = None) -> list[dict]:
        return self._load_or_fetch_pages("activity.json", params, "activities", max_rows=max_rows)

    def fetch_mechanisms(self, params: dict, max_rows: int | None = None) -> list[dict]:
        return self._load_or_fetch_pages("mechanism.json", params, "mechanisms", max_rows=max_rows)

    def get_molecule(self, molecule_chembl_id: str) -> dict:
        return self._load_or_fetch_one(f"molecule/{molecule_chembl_id}.json")


class PubchemClient:
    PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

    def __init__(self, cache_dir: Path, pause: float = 0.35):
        self.cache_dir = ensure_dir(cache_dir)
        self.pause = pause
        self.session = requests.Session()
        self.session.headers.update(
            {
                "Accept": "application/json",
                "User-Agent": "Rolv-target-chembl-lookup/0.1 research",
            }
        )

    def _get(self, url: str, params: dict | None = None) -> dict:
        for attempt in range(6):
            try:
                resp = self.session.get(url, params=params, timeout=120)
            except requests.RequestException:
                time.sleep(1.5 * (attempt + 1))
                continue

            if resp.status_code == 429:
                time.sleep(2 ** attempt + 1)
                continue
            if resp.status_code == 202:
                time.sleep(1.5 * (attempt + 1))
                continue
            if resp.status_code == 404:
                return {}
            if resp.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue

            resp.raise_for_status()
            if not resp.content:
                return {}
            try:
                return resp.json()
            except json.JSONDecodeError:
                return {}

        return {}

    def _post(self, url: str, data: dict) -> dict:
        for attempt in range(6):
            try:
                resp = self.session.post(url, data=data, timeout=180)
            except requests.RequestException:
                time.sleep(1.5 * (attempt + 1))
                continue

            if resp.status_code == 429:
                time.sleep(2 ** attempt + 1)
                continue
            if resp.status_code == 202:
                time.sleep(2.0 * (attempt + 1))
                continue
            if resp.status_code == 404:
                return {}
            if resp.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue

            resp.raise_for_status()
            if not resp.content:
                return {}
            try:
                return resp.json()
            except json.JSONDecodeError:
                return {}

        return {}

    def _cached(self, prefix: str, payload: dict, fetch) -> Any:
        cache_file = self.cache_dir / _cache_name(prefix, payload)
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        data = fetch()
        cache_file.write_text(json.dumps(data), encoding="utf-8")
        time.sleep(self.pause)
        return data

    def cid_from_inchikey(self, inchikey: str) -> int | None:
        if not inchikey:
            return None

        data = self._cached(
            "cid_ik",
            {"k": inchikey},
            lambda: self._get(f"{self.PUG}/compound/inchikey/{inchikey}/cids/JSON"),
        )
        cids = ((data.get("IdentifierList") or {}).get("CID")) or []
        return int(cids[0]) if cids else None

    def cid_from_smiles(self, smiles: str) -> int | None:
        if not smiles:
            return None

        data = self._cached(
            "cid_smi",
            {"s": smiles},
            lambda: self._post(f"{self.PUG}/compound/smiles/cids/JSON", {"smiles": smiles}),
        )
        cids = ((data.get("IdentifierList") or {}).get("CID")) or []
        return int(cids[0]) if cids else None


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


def largest_fragment_smiles(smiles: str | None) -> str | None:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None

    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if not frags:
        return Chem.MolToSmiles(mol, canonical=True)

    largest = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return Chem.MolToSmiles(largest, canonical=True)


def canonical_smiles(smiles: str | None) -> str | None:
    return largest_fragment_smiles(smiles)


def inchikey(smiles: str | None) -> str | None:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None

    try:
        return Chem.MolToInchiKey(mol)
    except Exception:
        return None


def connectivity_key(key: str | None) -> str | None:
    if not key:
        return None
    return key.split("-", 1)[0]


def svg_from_smiles(smiles: str | None, width: int = 210, height: int = 168) -> str:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return ""

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = True
    opts.bondLineWidth = 1.2
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()

    svg = drawer.GetDrawingText()
    svg = re.sub(r"<\?xml[^>]*>", "", svg)
    svg = re.sub(r"<!DOCTYPE[^>]*>", "", svg)
    svg = svg.replace("\n", " ")
    return svg.strip()


def format_activity(
    standard_type: str | None,
    value: float | None,
    units: str | None,
    pchembl: float | None,
) -> str:
    bits = []
    st = standard_type or "activity"

    if value is not None and units:
        if abs(value) >= 100:
            bits.append(f"{st} = {value:.0f} {units}")
        elif abs(value) >= 10:
            bits.append(f"{st} = {value:.1f} {units}")
        else:
            bits.append(f"{st} = {value:.2g} {units}")
    elif value is not None:
        bits.append(f"{st} = {value:.2g}")
    else:
        bits.append(st)

    if pchembl is not None:
        bits.append(f"pChEMBL {pchembl:.2f}")

    return "; ".join(bits)


def _float(value) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _activity_passes(act: dict, min_pchembl: float, allowed_types: set[str]) -> bool:
    if is_non_binder(act) or doc_excluded(act):
        return False

    stype = (act.get("standard_type") or "").upper()
    if allowed_types and stype not in allowed_types:
        return False

    pchembl = _float(act.get("pchembl_value"))
    return pchembl is not None and pchembl >= min_pchembl


def _best_activity_row(rows: list[dict]) -> dict:
    def key(act: dict) -> tuple:
        stype = (act.get("standard_type") or "").upper()
        tw = TYPE_WEIGHT.get(stype, 0.4)
        pchembl = _float(act.get("pchembl_value")) or 0.0
        conf = _float(act.get("confidence_score") or act.get("assay_confidence_score")) or 0.0
        return (pchembl, tw, conf)

    return max(rows, key=key)


def _mechanism_text(mechs: list[dict], want: str | None) -> str:
    if not mechs:
        return "no curated mechanism"

    texts = []
    for m in mechs:
        action = (m.get("action_type") or "").strip()
        moa = (m.get("mechanism_of_action") or "").strip()
        bit = action or moa

        if moa and action and action.lower() not in moa.lower():
            bit = f"{action}; {moa}"
        elif moa:
            bit = moa

        if bit:
            texts.append(bit)

    if not texts:
        return "no curated mechanism"

    joined = "; ".join(dict.fromkeys(texts))

    if want:
        want_l = want.lower()
        if any(
            want_l in (m.get("action_type") or "").lower()
            or want_l in (m.get("mechanism_of_action") or "").lower()
            for m in mechs
        ):
            return joined
        return f"{joined} (query asked for {want})"

    return joined


def _mechanism_match(mechs: list[dict], want: str | None) -> bool:
    if not want:
        return False

    want_l = want.lower()
    for m in mechs:
        blob = f"{m.get('action_type') or ''} {m.get('mechanism_of_action') or ''}".lower()
        if want_l in blob:
            return True

    return False


def _assay_weight(standard_type: str | None) -> float:
    return TYPE_WEIGHT.get((standard_type or "").upper(), 0.4)


def rank_score(
    pchembl: float,
    assay_w: float,
    n_docs: int,
    moa_match: bool,
    selectivity_known: bool,
) -> float:
    potency = min(max(pchembl / 10.0, 0.0), 1.0)

    evidence = 0.0
    if moa_match:
        evidence += 0.50
    if n_docs >= 3:
        evidence += 0.30
    elif n_docs >= 2:
        evidence += 0.20
    elif n_docs >= 1:
        evidence += 0.10
    if selectivity_known:
        evidence += 0.20

    evidence = min(evidence, 1.0)
    return 0.50 * potency + 0.25 * assay_w + 0.25 * evidence


def _usable_offtarget(act: dict, target_id: str, query_pref_name: str | None) -> bool:
    tid = act.get("target_chembl_id")
    if not tid or tid == target_id:
        return False

    name = (act.get("target_pref_name") or "").strip()
    name_l = name.lower()

    if name_l in SKIP_TARGET_NAMES:
        return False
    if query_pref_name and query_pref_name.lower() in name_l:
        return False

    organism = act.get("target_organism") or ""
    if organism not in {"", "Homo sapiens"}:
        return False

    if is_non_binder(act) or doc_excluded(act):
        return False

    return _float(act.get("pchembl_value")) is not None


def selectivity_note(
    target_id: str,
    target_pchembl: float,
    other_acts: list[dict],
    query_pref_name: str | None = None,
) -> str:
    by_target: dict[str, dict] = {}

    for act in other_acts:
        if not _usable_offtarget(act, target_id, query_pref_name):
            continue

        tid = act.get("target_chembl_id")
        pchembl = _float(act.get("pchembl_value")) or 0.0
        prev = by_target.get(tid)

        if prev is None or pchembl > prev["pchembl"]:
            by_target[tid] = {
                "pchembl": pchembl,
                "name": act.get("target_pref_name") or tid,
                "type": act.get("standard_type") or "",
            }

    if not by_target:
        return "unknown selectivity"

    off = max(by_target.values(), key=lambda r: r["pchembl"])
    delta = target_pchembl - off["pchembl"]
    name = off["name"]

    if len(name) > 42:
        name = name[:40] + "..."

    if delta >= 1.0:
        fold = 10 ** delta
        return f">={fold:.0f}-fold vs {name} (delta pChEMBL {delta:.1f})"
    if delta >= 0.3:
        fold = 10 ** delta
        return f"{fold:.1f}-fold vs {name} (delta pChEMBL {delta:.1f})"
    if delta >= 0:
        return f"weak vs {name} (delta pChEMBL {delta:.1f})"

    return f"stronger on {name} (delta pChEMBL {delta:.1f})"


def _plot_potency(df: pd.DataFrame, path: Path, target_name: str) -> None:
    if df.empty:
        return

    fig, ax = plt.subplots(figsize=(9.6, 5.4), dpi=160)
    ax.hist(df["pchembl"].astype(float), bins=18, color="#337ab7", edgecolor="white", linewidth=0.6)
    ax.set_xlabel("Best pChEMBL on the query target")
    ax.set_ylabel("Compounds")
    ax.set_title(target_name, fontsize=14)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def run_target_to_compound(config_path: str | Path, messages: list[str]) -> None:
    config = load_config(config_path)
    chembl_cfg = config.get("chembl") or {}
    ranking_cfg = config.get("ranking") or {}
    paths = config.get("paths") or {}

    output_dir = ensure_dir(resolve_path(paths.get("output_dir", "runs/target_lookup/outputs")))
    figures_dir = ensure_dir(resolve_path(paths.get("figures_dir", "runs/target_lookup/figures")))
    cache_dir = resolve_path(paths.get("cache_dir", "shared/cache"))

    target_query = str(config["target"]).strip()
    species = str(config.get("species", "Homo sapiens")).strip()

    mechanism = config.get("mechanism")
    mechanism = str(mechanism).strip() if mechanism else None

    min_pchembl = float(chembl_cfg.get("min_pchembl", 6.0))
    allowed_types = {str(t).upper() for t in (chembl_cfg.get("standard_types") or PREFERRED_TYPES)}

    top_n_table = int(ranking_cfg.get("top_n_table", 25))
    top_n_sel = int(ranking_cfg.get("top_n_selectivity", 40))
    top_n_full = int(ranking_cfg.get("top_n_full", 200))

    client = ChemblClient(cache_dir=cache_dir, api_base=chembl_cfg.get("api_base", DEFAULT_API))
    pubchem = PubchemClient(cache_dir=cache_dir)

    note(messages, f"Resolving target {target_query!r} ({species})...")
    target = client.resolve_target(
        target_query,
        species,
        chembl_cfg.get("target_type", "SINGLE PROTEIN"),
    )
    tid = target["target_chembl_id"]
    note(messages, f"Resolved target: {tid} {target['pref_name']} [{target['target_type']}]")

    act_params = {
        "target_chembl_id": tid,
        "assay_type": chembl_cfg.get("assay_type", "B"),
        "confidence_score__gte": int(chembl_cfg.get("min_confidence", 9)),
        "pchembl_value__gte": min_pchembl,
        "limit": 1000,
    }

    note(messages, "Fetching binding activities...")
    activities = client.fetch_activities(act_params)
    kept = [a for a in activities if _activity_passes(a, min_pchembl, allowed_types)]
    note(messages, f"Activities: {len(activities)} downloaded, {len(kept)} kept")

    note(messages, "Fetching mechanism records...")
    mechanisms = client.fetch_mechanisms({"target_chembl_id": tid, "limit": 1000})

    mech_by_mol: dict[str, list[dict]] = defaultdict(list)
    for m in mechanisms:
        mid = m.get("molecule_chembl_id")
        if mid:
            mech_by_mol[mid].append(m)

    by_mol: dict[str, list[dict]] = defaultdict(list)
    for act in kept:
        mid = act.get("molecule_chembl_id")
        if mid:
            by_mol[mid].append(act)

    collapsed: dict[str, dict] = {}

    for mid, rows in by_mol.items():
        best = _best_activity_row(rows)
        smiles = canonical_smiles(best.get("canonical_smiles"))

        if not smiles:
            mol = client.get_molecule(mid)
            structs = mol.get("molecule_structures") or {}
            smiles = canonical_smiles(structs.get("canonical_smiles"))

            pref = mol.get("pref_name")
            if pref:
                best["molecule_pref_name"] = pref

        ik = inchikey(smiles) if smiles else None
        conn = connectivity_key(ik) or mid
        docs = {a.get("document_chembl_id") for a in rows if a.get("document_chembl_id")}
        pchembl = _float(best.get("pchembl_value")) or 0.0

        rec = {
            "molecule_chembl_id": mid,
            "compound": best.get("molecule_pref_name") or mid,
            "smiles": smiles or best.get("canonical_smiles") or "",
            "inchikey": ik or "",
            "connectivity": conn,
            "activity_type": best.get("standard_type") or "",
            "standard_value": _float(best.get("standard_value")),
            "standard_units": best.get("standard_units") or "",
            "pchembl": pchembl,
            "activity_value": format_activity(
                best.get("standard_type"),
                _float(best.get("standard_value")),
                best.get("standard_units"),
                pchembl,
            ),
            "assay": best.get("assay_description") or best.get("assay_chembl_id") or "",
            "assay_chembl_id": best.get("assay_chembl_id") or "",
            "document_chembl_id": best.get("document_chembl_id") or "",
            "n_assays": len(rows),
            "n_documents": len(docs),
            "mechanisms": mech_by_mol.get(mid, []),
        }

        prev = collapsed.get(conn)
        if prev is None or pchembl > prev["pchembl"]:
            collapsed[conn] = rec

    note(messages, f"Molecules: {len(by_mol)} before collapse, {len(collapsed)} after collapse")

    prelim = sorted(collapsed.values(), key=lambda r: r["pchembl"], reverse=True)
    sel_pool = prelim[:top_n_sel]

    note(messages, f"Querying off-target activities for top {len(sel_pool)} compounds...")
    sel_map: dict[str, str] = {}

    for rec in sel_pool:
        other = client.fetch_activities(
            {
                "molecule_chembl_id": rec["molecule_chembl_id"],
                "assay_type": "B",
                "pchembl_value__gte": min_pchembl,
                "limit": 1000,
            },
            max_rows=1000,
        )
        sel_map[rec["molecule_chembl_id"]] = selectivity_note(
            tid,
            rec["pchembl"],
            other,
            query_pref_name=target.get("pref_name"),
        )

    scored = []

    for rec in collapsed.values():
        mechs = rec["mechanisms"]
        moa_match = _mechanism_match(mechs, mechanism)
        sel = sel_map.get(rec["molecule_chembl_id"], "unknown selectivity")

        rec = dict(rec)
        rec["mechanism"] = _mechanism_text(mechs, mechanism)
        rec["selectivity"] = sel
        rec["selectivity_known"] = sel != "unknown selectivity"
        rec["moa_match"] = moa_match
        rec["rank_score"] = rank_score(
            rec["pchembl"],
            _assay_weight(rec["activity_type"]),
            rec["n_documents"],
            moa_match,
            rec["selectivity_known"],
        )
        rec.pop("mechanisms", None)
        scored.append(rec)

    scored.sort(key=lambda r: (r["rank_score"], r["pchembl"], r["n_documents"]), reverse=True)

    for i, rec in enumerate(scored, start=1):
        rec["rank"] = i

    scored = scored[:top_n_full]

    note(messages, "Resolving PubChem CIDs for the top ranked compounds...")

    for rec in scored[:top_n_table]:
        cid = None
        if rec.get("inchikey"):
            cid = pubchem.cid_from_inchikey(rec["inchikey"])
        if cid is None and rec.get("smiles"):
            cid = pubchem.cid_from_smiles(rec["smiles"])

        rec["pubchem_cid"] = cid
        rec["structure_svg"] = svg_from_smiles(rec.get("smiles"))

    for rec in scored[top_n_table:]:
        rec["pubchem_cid"] = None
        rec["structure_svg"] = ""

    df = pd.DataFrame(scored)

    if "pubchem_cid" in df.columns:
        df["pubchem_cid"] = pd.to_numeric(df["pubchem_cid"], errors="coerce").astype("Int64")

    table_cols = [
        "rank",
        "compound",
        "molecule_chembl_id",
        "pubchem_cid",
        "smiles",
        "inchikey",
        "activity_type",
        "activity_value",
        "pchembl",
        "assay",
        "assay_chembl_id",
        "mechanism",
        "selectivity",
        "document_chembl_id",
        "n_assays",
        "n_documents",
        "rank_score",
        "moa_match",
    ]

    for col in table_cols:
        if col not in df.columns:
            df[col] = ""

    df[table_cols].to_csv(output_dir / "ranked_compounds.tsv", sep="\t", index=False)
    df.head(top_n_table)[table_cols].to_csv(output_dir / "ranked_compounds_top.tsv", sep="\t", index=False)

    svg_rows = [
        {
            "molecule_chembl_id": r["molecule_chembl_id"],
            "structure_svg": r.get("structure_svg") or "",
        }
        for r in scored[:top_n_table]
    ]
    (output_dir / "structures_top.json").write_text(json.dumps(svg_rows), encoding="utf-8")

    summary = {
        "target": target,
        "query": {
            "target": target_query,
            "species": species,
            "mechanism": mechanism,
        },
        "filters": {
            "assay_type": chembl_cfg.get("assay_type", "B"),
            "min_confidence": int(chembl_cfg.get("min_confidence", 9)),
            "min_pchembl": min_pchembl,
            "standard_types": sorted(allowed_types),
        },
        "n_activities_downloaded": len(activities),
        "n_activities_kept": len(kept),
        "n_molecules": len(by_mol),
        "n_collapsed": len(collapsed),
        "n_mechanisms": len(mechanisms),
        "n_ranked": len(scored),
        "n_with_moa_match": int(sum(1 for r in scored if r["moa_match"])),
        "n_selectivity_known": int(sum(1 for r in scored[:top_n_sel] if r["selectivity_known"])),
        "n_unknown_selectivity": int(sum(1 for r in scored[:top_n_sel] if not r["selectivity_known"])),
        "ranking": {
            "formula": "0.50 * min(pChEMBL/10, 1) + 0.25 * assay_type_weight + 0.25 * evidence",
            "evidence": "MOA match 0.50, document count 0.10-0.30, known selectivity 0.20",
            "top_n_table": top_n_table,
        },
        "top_compound": {
            "compound": scored[0]["compound"] if scored else None,
            "molecule_chembl_id": scored[0]["molecule_chembl_id"] if scored else None,
            "pchembl": scored[0]["pchembl"] if scored else None,
            "smiles": scored[0]["smiles"] if scored else None,
        },
    }

    (output_dir / "target_resolution.json").write_text(json.dumps(target, indent=2), encoding="utf-8")
    (output_dir / "run_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    _plot_potency(df, figures_dir / "pchembl_distribution.png", target.get("pref_name") or target_query)

    note(messages, f"Wrote {output_dir / 'ranked_compounds.tsv'}")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []

    resolved = read_json("resolved_parameters.json")
    run_target_ranking = bool(resolved.get("run_target_ranking", True))

    if not run_target_ranking:
        manifest = {
            "status": "skipped",
            "reason": "Target ranking disabled because no target query was provided.",
            "outputs": [],
        }
        write_json(MANIFEST_NAME, manifest)

        log_lines = [
            "Rank Target Compounds node complete.",
            "Status: SKIPPED",
            "Target ranking enabled: False",
            "Reason: no target query was provided.",
            f"Outputs written: {MANIFEST_NAME}.",
        ]

        Path(LOG_NAME).write_text("\n".join(log_lines) + "\n", encoding="utf-8")
        print("\n".join(log_lines))
        return

    target_config = Path(TARGET_CONFIG_NAME)
    if not target_config.exists():
        errors.append(f"Missing required config file: {TARGET_CONFIG_NAME}")

    if errors:
        write_json(MANIFEST_NAME, {"status": "fail", "errors": errors, "warnings": warnings})
        fail(errors, warnings)

    try:
        run_target_to_compound(TARGET_CONFIG_NAME, messages)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
        write_json(
            MANIFEST_NAME,
            {
                "status": "fail",
                "errors": errors,
                "warnings": warnings,
                "log": LOG_NAME,
            },
        )
        Path(LOG_NAME).write_text("\n".join(messages + ["", f"ERROR: {errors[-1]}"]) + "\n", encoding="utf-8")
        fail(errors, warnings)

    missing_outputs = [str(path).replace("\\", "/") for path in EXPECTED_OUTPUTS if not path.exists()]
    if missing_outputs:
        errors.extend(f"Missing expected output: {path}" for path in missing_outputs)

    missing_figures = [str(path).replace("\\", "/") for path in EXPECTED_FIGURES if not path.exists()]
    warnings.extend(f"Missing expected figure: {path}" for path in missing_figures)

    if errors:
        write_json(
            MANIFEST_NAME,
            {
                "status": "fail",
                "errors": errors,
                "warnings": warnings,
                "log": LOG_NAME,
            },
        )
        Path(LOG_NAME).write_text("\n".join(messages) + "\n", encoding="utf-8")
        fail(errors, warnings)

    run_summary = read_json("runs/target_lookup/outputs/run_summary.json")
    target = run_summary.get("target") or {}
    query = run_summary.get("query") or {}
    top = run_summary.get("top_compound") or {}

    artifacts = [file_info(path) for path in EXPECTED_OUTPUTS + EXPECTED_FIGURES]

    manifest = {
        "status": "pass",
        "implementation": "self-contained node with inlined target_to_compound, ChEMBL, PubChem, and chemistry logic",
        "config": TARGET_CONFIG_NAME,
        "log": LOG_NAME,
        "artifacts": artifacts,
    }
    write_json(MANIFEST_NAME, manifest)

    ranked_rows = count_tsv_rows(Path("runs/target_lookup/outputs/ranked_compounds.tsv"))
    top_rows = count_tsv_rows(Path("runs/target_lookup/outputs/ranked_compounds_top.tsv"))

    log_lines = [
        "Rank Target Compounds node complete.",
        "Status: PASS",
        f"Target query: {query.get('target', resolved.get('target', 'unknown'))}",
        f"Resolved target: {target.get('pref_name', 'unknown')}",
        f"Resolved ChEMBL target ID: {target.get('target_chembl_id', 'unknown')}",
        f"Species: {query.get('species', resolved.get('species', 'unknown'))}",
        f"Mechanism filter: {query.get('mechanism') or 'none'}",
        f"Activities downloaded: {run_summary.get('n_activities_downloaded', 'unknown')}",
        f"Activities kept: {run_summary.get('n_activities_kept', 'unknown')}",
        f"Molecules before parent collapse: {run_summary.get('n_molecules', 'unknown')}",
        f"Ranked parent compounds: {run_summary.get('n_ranked', ranked_rows)}",
        f"Top table rows: {top_rows}",
        f"Mechanism matches: {run_summary.get('n_with_moa_match', 'unknown')}",
        f"Known selectivity rows: {run_summary.get('n_selectivity_known', 'unknown')}",
        f"Unknown selectivity rows: {run_summary.get('n_unknown_selectivity', 'unknown')}",
        f"Top compound: {top.get('compound') or 'none'}",
        f"Top compound ChEMBL ID: {top.get('molecule_chembl_id') or 'none'}",
        f"Top compound pChEMBL: {top.get('pchembl') if top.get('pchembl') is not None else 'none'}",
        f"Warnings: {len(warnings)}",
        "Errors: 0",
        "Outputs written: ranked_compounds.tsv, ranked_compounds_top.tsv, run_summary.json, target_resolution.json, structures_top.json, pchembl_distribution.png, pchembl_distribution.svg, target_to_compound_manifest.json, target_to_compound.log.",
    ]

    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)

    Path(LOG_NAME).write_text("\n".join(messages + [""] + log_lines) + "\n", encoding="utf-8")
    print("\n".join(log_lines))


if __name__ == "__main__":
    main()