#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import re
import time
from functools import lru_cache
from pathlib import Path
from typing import Any
from urllib.parse import quote

import matplotlib.pyplot as plt
import pandas as pd
import requests
import yaml
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

ANALOG_CONFIG_NAME = "analog_query.yaml"
LOG_NAME = "analog_discovery.log"
MANIFEST_NAME = "analog_discovery_manifest.json"

ROOT = Path.cwd().resolve()
DEFAULT_API = "https://www.ebi.ac.uk/chembl/api/data"

MORGAN_RADIUS = 2
MORGAN_NBITS = 2048
FINGERPRINT_METHOD = "Morgan fingerprint, radius 2, 2048 bits, Tanimoto similarity"
_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_NBITS)

RANKED_COMPOUNDS = Path("runs/target_lookup/outputs/ranked_compounds.tsv")

EXPECTED_OUTPUTS = [
    Path("runs/target_lookup/outputs/analogs.tsv"),
    Path("runs/target_lookup/outputs/analog_summary.json"),
    Path("runs/target_lookup/outputs/query_compound.json"),
    Path("runs/target_lookup/outputs/analog_structures.json"),
]

EXPECTED_FIGURES = [
    Path("runs/target_lookup/figures/analog_similarity.png"),
    Path("runs/target_lookup/figures/analog_similarity.svg"),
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
        "Discover Structural Analogs node complete.",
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
    raise SystemExit("Structural analog discovery failed.")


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
        for attempt in range(6):
            try:
                resp = self.session.get(url, params=params, timeout=120)
            except requests.RequestException:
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

        return {}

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

    def fetch_activities(self, params: dict, max_rows: int | None = None) -> list[dict]:
        return self._load_or_fetch_pages("activity.json", params, "activities", max_rows=max_rows)

    def fetch_mechanisms(self, params: dict, max_rows: int | None = None) -> list[dict]:
        return self._load_or_fetch_pages("mechanism.json", params, "mechanisms", max_rows=max_rows)

    def get_molecule(self, molecule_chembl_id: str) -> dict:
        return self._load_or_fetch_one(f"molecule/{molecule_chembl_id}.json")

    def lookup_molecule_by_inchikey(self, inchikey_value: str) -> dict | None:
        data = self._load_or_fetch_one(
            "molecule.json",
            {"molecule_structures__standard_inchi_key": inchikey_value, "limit": 5},
        )
        mols = data.get("molecules") or []
        return mols[0] if mols else None

    def similarity(self, smiles: str, percent: int, limit: int = 80) -> list[dict]:
        encoded = quote(smiles, safe="")
        endpoint = f"similarity/{encoded}/{int(percent)}.json"
        cache_file = self.cache_dir / _cache_name("sim", {"s": smiles, "p": percent, "l": limit})

        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        rows: list[dict] = []
        offset = 0
        page_size = min(limit, 100)

        while len(rows) < limit:
            data = self._get(
                f"{self.api_base}/{endpoint}",
                {"limit": page_size, "offset": offset},
            )
            chunk = data.get("molecules") or []
            rows.extend(chunk)

            meta = data.get("page_meta") or {}
            if not meta.get("next") or not chunk:
                break

            offset += page_size
            time.sleep(self.pause)

        rows = rows[:limit]
        cache_file.write_text(json.dumps(rows), encoding="utf-8")
        return rows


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

    def cid_from_inchikey(self, inchikey_value: str) -> int | None:
        if not inchikey_value:
            return None

        data = self._cached(
            "cid_ik",
            {"k": inchikey_value},
            lambda: self._get(f"{self.PUG}/compound/inchikey/{inchikey_value}/cids/JSON"),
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

    def properties_for_cids(self, cids: list[int], props: str | None = None) -> list[dict]:
        if not cids:
            return []

        props = props or (
            "MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,"
            "IUPACName,XLogP,TPSA,Title,InChIKey"
        )

        out: list[dict] = []
        for i in range(0, len(cids), 80):
            chunk = [int(c) for c in cids[i : i + 80]]
            key = ",".join(str(c) for c in chunk)
            data = self._cached(
                "props",
                {"c": key, "p": props},
                lambda key=key, props=props: self._get(
                    f"{self.PUG}/compound/cid/{key}/property/{props}/JSON"
                ),
            )
            table = (data.get("PropertyTable") or {}).get("Properties") or []
            out.extend(table)

        return out

    def similarity_cids(self, smiles: str, threshold: int = 70, max_records: int = 80) -> list[int]:
        data = self._cached(
            "sim2d",
            {"s": smiles, "t": threshold, "n": max_records},
            lambda: self._post(
                f"{self.PUG}/compound/fastsimilarity_2d/smiles/cids/JSON",
                {
                    "smiles": smiles,
                    "Threshold": str(int(threshold)),
                    "MaxRecords": str(int(max_records)),
                },
            ),
        )
        cids = ((data.get("IdentifierList") or {}).get("CID")) or []
        return [int(c) for c in cids][:max_records]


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


@lru_cache(maxsize=20000)
def morgan_fp_bits(smiles: str) -> DataStructs.ExplicitBitVect | None:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return None
    return _MORGAN.GetFingerprint(mol)


def tanimoto(smiles_a: str, smiles_b: str) -> float | None:
    fp_a = morgan_fp_bits(smiles_a)
    fp_b = morgan_fp_bits(smiles_b)

    if fp_a is None or fp_b is None:
        return None

    return float(DataStructs.TanimotoSimilarity(fp_a, fp_b))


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


def rdkit_properties(smiles: str | None) -> dict:
    mol = mol_from_smiles(smiles)
    if mol is None:
        return {}

    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": round(rdMolDescriptors.CalcExactMolWt(mol), 1),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "logp": round(rdMolDescriptors.CalcCrippenDescriptors(mol)[0], 2),
        "hbd": int(rdMolDescriptors.CalcNumHBD(mol)),
        "hba": int(rdMolDescriptors.CalcNumHBA(mol)),
    }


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


def analog_config_uses_task1(path: Path, resolved: dict) -> bool:
    if not path.exists():
        return not bool(resolved.get("explicit_compound_query", False))

    config = load_config(path)
    return bool(config.get("from_task1", not bool(resolved.get("explicit_compound_query", False))))


def resolve_query(config: dict, chembl: ChemblClient, pubchem: PubchemClient) -> dict:
    smiles = config.get("smiles")
    chembl_id = config.get("chembl_id")
    cid = config.get("pubchem_cid")
    source = None

    if config.get("from_task1"):
        ranked_path = resolve_path(config.get("task1_ranked", "runs/target_lookup/outputs/ranked_compounds.tsv"))

        if ranked_path.exists():
            df = pd.read_csv(ranked_path, sep="\t")
            if not df.empty:
                row = df.iloc[0]
                chembl_id = chembl_id or (
                    None if pd.isna(row.get("molecule_chembl_id")) else str(row["molecule_chembl_id"])
                )
                smiles = smiles or (None if pd.isna(row.get("smiles")) else str(row["smiles"]))
                source = f"task1 rank 1 ({row.get('compound')})"

    if not chembl_id and not smiles and not cid:
        fallback = config.get("fallback_chembl_id")
        if fallback:
            chembl_id = fallback
            source = source or f"fallback {chembl_id}"

    name = None
    inchikey_value = None

    if chembl_id:
        mol = chembl.get_molecule(str(chembl_id))
        structs = mol.get("molecule_structures") or {}
        smiles = canonical_smiles(smiles) or canonical_smiles(structs.get("canonical_smiles"))
        name = mol.get("pref_name") or str(chembl_id)
        inchikey_value = structs.get("standard_inchi_key") or inchikey(smiles)
        source = source or f"chembl_id {chembl_id}"

        if not cid and inchikey_value:
            cid = pubchem.cid_from_inchikey(inchikey_value)

    elif cid:
        props = pubchem.properties_for_cids([int(cid)])
        if not props:
            raise RuntimeError(f"PubChem CID {cid} not found")

        smiles = canonical_smiles(smiles or props[0].get("CanonicalSMILES") or props[0].get("IsomericSMILES"))
        name = props[0].get("Title") or f"CID {cid}"
        inchikey_value = props[0].get("InChIKey") or inchikey(smiles)
        source = source or f"pubchem_cid {cid}"

        hit = chembl.lookup_molecule_by_inchikey(inchikey_value) if inchikey_value else None
        if hit:
            chembl_id = hit.get("molecule_chembl_id")
            name = hit.get("pref_name") or name

    elif smiles:
        smiles = canonical_smiles(smiles)
        inchikey_value = inchikey(smiles)
        name = "query"
        source = source or "smiles"

        if inchikey_value:
            hit = chembl.lookup_molecule_by_inchikey(inchikey_value)
            if hit:
                chembl_id = hit.get("molecule_chembl_id")
                name = hit.get("pref_name") or chembl_id

            cid = pubchem.cid_from_inchikey(inchikey_value)

    if not smiles:
        raise RuntimeError("Could not resolve a query structure.")

    if not cid and inchikey_value:
        cid = pubchem.cid_from_inchikey(inchikey_value)
    if not cid:
        cid = pubchem.cid_from_smiles(smiles)

    return {
        "name": name,
        "smiles": smiles,
        "inchikey": inchikey_value,
        "chembl_id": chembl_id,
        "pubchem_cid": cid,
        "source": source,
        "structure_svg": svg_from_smiles(smiles, width=180, height=140),
        "properties": rdkit_properties(smiles),
        "fingerprint_method": FINGERPRINT_METHOD,
        "morgan_radius": MORGAN_RADIUS,
        "morgan_nbits": MORGAN_NBITS,
    }


def _mol_smiles(mol: dict) -> str | None:
    structs = mol.get("molecule_structures") or {}
    return canonical_smiles(structs.get("canonical_smiles") or mol.get("canonical_smiles"))


def bioactivity_summary(chembl: ChemblClient, molecule_chembl_id: str | None) -> dict:
    empty = {"known_bioactivity": "", "target": "", "reference": ""}

    if not molecule_chembl_id:
        return empty

    acts = chembl.fetch_activities(
        {
            "molecule_chembl_id": molecule_chembl_id,
            "assay_type": "B",
            "pchembl_value__gte": 5.0,
            "limit": 100,
        },
        max_rows=100,
    )

    if not acts:
        mechs = chembl.fetch_mechanisms(
            {"molecule_chembl_id": molecule_chembl_id, "limit": 50},
            max_rows=50,
        )
        if not mechs:
            return empty

        m = mechs[0]
        return {
            "known_bioactivity": m.get("mechanism_of_action") or m.get("action_type") or "curated mechanism",
            "target": m.get("target_pref_name") or m.get("target_chembl_id") or "",
            "reference": m.get("mechanism_comment") or "",
        }

    skip = {"unchecked", "unspecified", "not determined"}
    usable = [
        a
        for a in acts
        if (a.get("target_pref_name") or "").strip().lower() not in skip and a.get("target_chembl_id")
    ]

    pool = usable or acts
    best = max(pool, key=lambda a: _float(a.get("pchembl_value")) or 0.0)

    return {
        "known_bioactivity": format_activity(
            best.get("standard_type"),
            _float(best.get("standard_value")),
            best.get("standard_units"),
            _float(best.get("pchembl_value")),
        ),
        "target": best.get("target_pref_name") or best.get("target_chembl_id") or "",
        "reference": best.get("document_chembl_id") or "",
    }


def property_text(smiles: str, pubchem_row: dict | None) -> str:
    rd = rdkit_properties(smiles)
    bits = []

    formula = (pubchem_row or {}).get("MolecularFormula") or rd.get("formula")
    mw = (pubchem_row or {}).get("MolecularWeight") or rd.get("mw")
    tpsa = (pubchem_row or {}).get("TPSA") or rd.get("tpsa")
    logp = (pubchem_row or {}).get("XLogP")

    if logp is None:
        logp = rd.get("logp")

    if formula:
        bits.append(str(formula))
    if mw is not None:
        bits.append(f"MW {float(mw):.0f}")
    if logp is not None:
        bits.append(f"logP {float(logp):.1f}")
    if tpsa is not None:
        bits.append(f"TPSA {float(tpsa):.0f}")

    return "; ".join(bits)


def _plot_similarity(df: pd.DataFrame, path: Path, query_name: str) -> None:
    if df.empty:
        return

    fig, ax = plt.subplots(figsize=(9.6, 5.4), dpi=160)
    ax.hist(df["similarity"].astype(float), bins=12, color="#337ab7", edgecolor="white", linewidth=0.6)
    ax.set_xlabel("Tanimoto (Morgan r=2)")
    ax.set_ylabel("Analogs")
    ax.set_title(query_name, fontsize=14)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def run_analog_discovery(config_path: str | Path, messages: list[str]) -> None:
    config = load_config(config_path)
    paths = config.get("paths") or {}
    pool = config.get("candidate_pool") or {}

    output_dir = ensure_dir(resolve_path(paths.get("output_dir", "runs/target_lookup/outputs")))
    figures_dir = ensure_dir(resolve_path(paths.get("figures_dir", "runs/target_lookup/figures")))
    cache_dir = resolve_path(paths.get("cache_dir", "shared/cache"))

    threshold = float(config.get("similarity_threshold", 0.70))
    max_results = int(config.get("max_results", 50))
    chembl_limit = int(pool.get("chembl_limit", 80))
    pubchem_limit = int(pool.get("pubchem_limit", 80))

    chembl = ChemblClient(cache_dir=cache_dir, api_base=DEFAULT_API)
    pubchem = PubchemClient(cache_dir=cache_dir)

    query = resolve_query(config, chembl, pubchem)

    note(messages, f"Query compound: {query['name']}")
    note(messages, f"Query ChEMBL ID: {query.get('chembl_id') or 'none'}")
    note(messages, f"Query PubChem CID: {query.get('pubchem_cid') or 'none'}")
    note(messages, f"Fingerprint method: {FINGERPRINT_METHOD}")

    percent = max(1, min(100, int(round(threshold * 100))))

    note(messages, f"Searching ChEMBL similarity candidates at {percent}% or higher...")
    chembl_hits = chembl.similarity(query["smiles"], percent, limit=chembl_limit)
    note(messages, f"ChEMBL candidate hits: {len(chembl_hits)}")

    note(messages, f"Searching PubChem similarity candidates at threshold {percent}...")
    pc_cids = pubchem.similarity_cids(query["smiles"], threshold=percent, max_records=pubchem_limit)
    pc_props = {int(r["CID"]): r for r in pubchem.properties_for_cids(pc_cids) if r.get("CID") is not None}
    note(messages, f"PubChem candidate hits: {len(pc_cids)}")

    candidates: dict[str, dict] = {}

    def add(
        smiles: str | None,
        *,
        name: str | None,
        chembl_id: str | None,
        cid: int | None,
        sources: list[str],
    ) -> None:
        smi = canonical_smiles(smiles)
        if not smi:
            return

        ik = inchikey(smi)
        if not ik:
            return

        if ik == query.get("inchikey"):
            return

        rec = candidates.get(ik)

        if rec is None:
            candidates[ik] = {
                "inchikey": ik,
                "smiles": smi,
                "compound": name or chembl_id or (f"CID {cid}" if cid else ik[:14]),
                "chembl_id": chembl_id,
                "pubchem_cid": cid,
                "sources": list(sources),
            }
            return

        for source in sources:
            if source not in rec["sources"]:
                rec["sources"].append(source)

        if chembl_id and not rec.get("chembl_id"):
            rec["chembl_id"] = chembl_id
        if cid and not rec.get("pubchem_cid"):
            rec["pubchem_cid"] = cid
        if name and rec["compound"] in {rec.get("chembl_id"), rec["inchikey"][:14]}:
            rec["compound"] = name

    for mol in chembl_hits:
        add(
            _mol_smiles(mol),
            name=mol.get("pref_name"),
            chembl_id=mol.get("molecule_chembl_id"),
            cid=None,
            sources=["ChEMBL"],
        )

    for cid, row in pc_props.items():
        add(
            row.get("CanonicalSMILES") or row.get("IsomericSMILES"),
            name=row.get("Title"),
            chembl_id=None,
            cid=int(cid),
            sources=["PubChem"],
        )

    note(messages, f"Unique candidate compounds: {len(candidates)}")

    ranked = []
    for rec in candidates.values():
        sim = tanimoto(query["smiles"], rec["smiles"])
        if sim is None or sim < threshold:
            continue

        rec = dict(rec)
        rec["similarity"] = round(float(sim), 3)
        ranked.append(rec)

    ranked.sort(key=lambda r: r["similarity"], reverse=True)
    ranked = ranked[:max_results]

    for rec in [r for r in ranked if not r.get("pubchem_cid") and r.get("inchikey")]:
        rec["pubchem_cid"] = pubchem.cid_from_inchikey(rec["inchikey"])

    for rec in [r for r in ranked if not r.get("chembl_id") and r.get("inchikey")]:
        hit = chembl.lookup_molecule_by_inchikey(rec["inchikey"])
        if hit:
            rec["chembl_id"] = hit.get("molecule_chembl_id")
            rec["compound"] = hit.get("pref_name") or rec["compound"]

    note(messages, f"Analogs above threshold: {len(ranked)}")
    note(messages, f"Annotating bioactivity for {len(ranked)} analogs...")

    cid_list = [int(r["pubchem_cid"]) for r in ranked if r.get("pubchem_cid")]
    pc_map = {int(r["CID"]): r for r in pubchem.properties_for_cids(cid_list) if r.get("CID") is not None}

    rows = []
    for rec in ranked:
        bio = bioactivity_summary(chembl, rec.get("chembl_id"))
        pc_row = pc_map.get(int(rec["pubchem_cid"])) if rec.get("pubchem_cid") else None

        rows.append(
            {
                "compound": rec["compound"],
                "chembl_id": rec.get("chembl_id") or "",
                "pubchem_cid": rec.get("pubchem_cid") or "",
                "smiles": rec["smiles"],
                "inchikey": rec["inchikey"],
                "similarity": rec["similarity"],
                "properties": property_text(rec["smiles"], pc_row),
                "known_bioactivity": bio["known_bioactivity"] or "none retrieved",
                "target": bio["target"] or "",
                "reference": bio["reference"] or "",
                "sources": ",".join(rec.get("sources") or []),
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(output_dir / "analogs.tsv", sep="\t", index=False)

    svg_rows = [
        {"inchikey": r["inchikey"], "structure_svg": svg_from_smiles(r["smiles"])}
        for r in rows
    ]
    (output_dir / "analog_structures.json").write_text(json.dumps(svg_rows), encoding="utf-8")

    query_path = resolve_path(paths.get("query_json", "runs/target_lookup/outputs/query_compound.json"))
    ensure_dir(query_path.parent)
    query_path.write_text(json.dumps(query, indent=2), encoding="utf-8")

    summary = {
        "query": {k: v for k, v in query.items() if k != "structure_svg"},
        "fingerprint_method": FINGERPRINT_METHOD,
        "similarity_threshold": threshold,
        "max_results": max_results,
        "n_chembl_hits": len(chembl_hits),
        "n_pubchem_hits": len(pc_cids),
        "n_unique_candidates": len(candidates),
        "n_above_threshold": len(ranked),
        "note": (
            "ChEMBL and PubChem similarity searches were used only to assemble a candidate pool. "
            "Reported similarity scores are RDKit Morgan radius 2 / Tanimoto and are not interchangeable "
            "with PubChem CACTVS or ChEMBL native similarity values."
        ),
    }
    (output_dir / "analog_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    _plot_similarity(df, figures_dir / "analog_similarity.png", query["name"])
    note(messages, f"Wrote {output_dir / 'analogs.tsv'}")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []

    resolved = read_json("resolved_parameters.json")

    analog_config = Path(ANALOG_CONFIG_NAME)
    if not analog_config.exists():
        errors.append(f"Missing required config file: {ANALOG_CONFIG_NAME}")

    if errors:
        write_json(MANIFEST_NAME, {"status": "fail", "errors": errors, "warnings": warnings})
        fail(errors, warnings)

    uses_task1 = analog_config_uses_task1(analog_config, resolved)
    if uses_task1 and not RANKED_COMPOUNDS.exists():
        errors.append(
            "analog_query.yaml is configured to use the top ranked target compound, "
            f"but {RANKED_COMPOUNDS} was not found."
        )

    if errors:
        write_json(MANIFEST_NAME, {"status": "fail", "errors": errors, "warnings": warnings})
        fail(errors, warnings)

    try:
        run_analog_discovery(ANALOG_CONFIG_NAME, messages)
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

    analog_summary = read_json("runs/target_lookup/outputs/analog_summary.json")
    query = analog_summary.get("query") or {}

    artifacts = [file_info(path) for path in EXPECTED_OUTPUTS + EXPECTED_FIGURES]
    manifest = {
        "status": "pass",
        "implementation": "self-contained node with inlined structural analog discovery, ChEMBL, PubChem, and chemistry logic",
        "config": ANALOG_CONFIG_NAME,
        "log": LOG_NAME,
        "artifacts": artifacts,
    }
    write_json(MANIFEST_NAME, manifest)

    analog_rows = count_tsv_rows(Path("runs/target_lookup/outputs/analogs.tsv"))
    analog_query_mode = "top ranked target compound" if uses_task1 else "explicit compound"

    log_lines = [
        "Discover Structural Analogs node complete.",
        "Status: PASS",
        f"Analog query mode: {analog_query_mode}",
        f"Query compound: {query.get('name') or 'unknown'}",
        f"Query ChEMBL ID: {query.get('chembl_id') or 'none'}",
        f"Query PubChem CID: {query.get('pubchem_cid') or 'none'}",
        f"Fingerprint method: {analog_summary.get('fingerprint_method', 'unknown')}",
        f"Similarity threshold: {analog_summary.get('similarity_threshold', 'unknown')}",
        f"ChEMBL similarity hits: {analog_summary.get('n_chembl_hits', 'unknown')}",
        f"PubChem similarity hits: {analog_summary.get('n_pubchem_hits', 'unknown')}",
        f"Unique candidate compounds: {analog_summary.get('n_unique_candidates', 'unknown')}",
        f"Analogs above threshold: {analog_summary.get('n_above_threshold', analog_rows)}",
        f"Analog table rows: {analog_rows}",
        f"Warnings: {len(warnings)}",
        "Errors: 0",
        "Outputs written: analogs.tsv, analog_summary.json, query_compound.json, analog_structures.json, analog_similarity.png, analog_similarity.svg, analog_discovery_manifest.json, analog_discovery.log.",
    ]

    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)

    Path(LOG_NAME).write_text("\n".join(messages + [""] + log_lines) + "\n", encoding="utf-8")
    print("\n".join(log_lines))


if __name__ == "__main__":
    main()