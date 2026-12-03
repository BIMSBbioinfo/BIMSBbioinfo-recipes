#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import re
import shutil
import time
from pathlib import Path
from typing import Any

import requests
import yaml

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
MAX_PDB_CANDIDATES = 80            # PDB entries examined for each protein
MIN_COVERAGE = 0.2                 # a PDB entry must contain at least this fraction of the protein sequence
MAX_UNIPROT_HITS_SHOWN = 3         # alternatives named in the warning when a name matches several proteins

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "resolve_protein_structures.log"
MANIFEST_NAME = "resolve_protein_structures_manifest.json"

ROOT = Path.cwd().resolve()

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb/{acc}.json"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry"
RCSB_PDB = "https://files.rcsb.org/download/{pdb_id}.pdb"
AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
AF_PDB = "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_{ver}.pdb"

USER_AGENT = "Rolv-pocketvina-docking/0.2 research"

SUMMARY_FILE = Path("runs/pocketvina_docking/outputs/protein_summary.json")
EXPECTED_OUTPUTS = [SUMMARY_FILE]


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
    return text or "target"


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

    def post_json(self, url: str, body: dict, prefix: str = "post") -> dict | list:
        def fetch():
            for attempt in range(6):
                try:
                    resp = self.session.post(url, json=body, timeout=120)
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

                return resp.json()

            return {}

        return self.cached(prefix, {"u": url, "b": body}, fetch)

    def download(self, url: str, dest: Path, prefix: str = "bin") -> Path:
        dest.parent.mkdir(parents=True, exist_ok=True)

        if dest.exists() and dest.stat().st_size > 0:
            return dest

        marker = self.cache_dir / _cache_name(prefix, {"u": url, "d": str(dest.name)})

        for attempt in range(6):
            try:
                resp = self.session.get(url, timeout=180)
            except requests.RequestException:
                time.sleep(1.5 * (attempt + 1))
                continue

            if resp.status_code in {429, 202} or resp.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue

            resp.raise_for_status()
            dest.write_bytes(resp.content)
            marker.write_text(json.dumps({"url": url, "bytes": dest.stat().st_size}), encoding="utf-8")
            time.sleep(self.pause)
            return dest

        raise RuntimeError(f"failed to download {url}")


def _uniprot_record(data: dict) -> dict:
    genes = []
    for item in data.get("genes") or []:
        val = ((item.get("geneName") or {}).get("value")) or ""
        if val:
            genes.append(val)

    rec = data.get("proteinDescription") or {}
    rec_name = ((rec.get("recommendedName") or {}).get("fullName") or {}).get("value")
    seq = (data.get("sequence") or {}).get("value") or ""

    pdbs = []
    for xref in data.get("uniProtKBCrossReferences") or []:
        if xref.get("database") == "PDB":
            pdbs.append(xref.get("id"))

    return {
        "accession": data.get("primaryAccession") or data.get("uniProtkbId"),
        "id": data.get("uniProtkbId"),
        "gene": genes[0] if genes else None,
        "protein_name": rec_name,
        "organism": ((data.get("organism") or {}).get("scientificName")),
        "length": len(seq),
        "pdb_xrefs": pdbs,
    }


def download_alphafold(http: HttpCache, accession: str, version: str, dest: Path) -> Path:
    url = AF_PDB.format(acc=accession, ver=version)
    return http.download(url, dest, prefix="af_pdb")


def coverage_by_pdb(uniprot_data: dict) -> dict[str, int]:
    """Residues of the UniProt sequence that each PDB entry contains, from the Chains property of the
    UniProt cross-references (for example "A/B/X=672-998"); the union of the ranges, so copies in the crystal do not count."""
    out: dict[str, int] = {}
    for xref in uniprot_data.get("uniProtKBCrossReferences") or []:
        if xref.get("database") != "PDB":
            continue
        chains = next((p.get("value") for p in xref.get("properties") or [] if p.get("key") == "Chains"), "") or ""
        ranges = sorted((int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)", chains))
        covered, end = 0, 0
        for start, stop in ranges:
            start = max(start, end + 1)
            if stop >= start:
                covered += stop - start + 1
                end = stop
        if covered and xref.get("id"):
            out[str(xref["id"]).upper()] = covered
    return out


def clean_query(text: str) -> str:
    return re.sub(r'["()\\]', " ", text).strip()


def uniprot_for(http: "HttpCache", entry: dict, organism_id: int, warnings: list[str]) -> dict:
    """UniProt record of a protein given by accession, gene symbol or protein name."""
    if entry.get("uniprot"):
        acc = str(entry["uniprot"]).strip().upper()
        data = http.get_json(UNIPROT_ENTRY.format(acc=acc), prefix="uniprot_acc")
        if data and data.get("primaryAccession"):
            record = _uniprot_record(data)
            record["pdb_coverage"] = coverage_by_pdb(data)
            return record
        raise RuntimeError(f"UniProt accession {acc} was not found")

    query = clean_query(entry["query"])
    fields = "accession,id,gene_names,organism_name,protein_name,sequence,xref_pdb"
    attempts = []
    if not re.search(r"\s", query):
        attempts.append((f"gene_exact:{query} AND organism_id:{organism_id} AND reviewed:true", "gene"))
    attempts.append((f'(protein_name:"{query}"' + (f" OR gene:{query}" if not re.search(r"\s", query) else "")
                     + f") AND organism_id:{organism_id} AND reviewed:true", "name"))
    for text, how in attempts:
        data = http.get_json(
            UNIPROT_SEARCH,
            params={"query": text, "format": "json", "size": 25 if how == "name" else 5, "fields": fields},
            prefix="uniprot_search",
        )
        results = (data or {}).get("results") or []
        if not results:
            continue
        # an entry whose own protein name or gene symbol is the query comes before entries that only mention it
        records = [(_uniprot_record(r), r) for r in results]
        wanted = query.lower()
        exact = [x for x in records if (x[0].get("protein_name") or "").lower() == wanted or (x[0].get("gene") or "").lower() == wanted]
        chosen, raw = (exact or records)[0]
        chosen["pdb_coverage"] = coverage_by_pdb(raw)
        if how == "name" and not exact and len(records) > 1:
            others = [x[0] for x in records if x[0]["accession"] != chosen["accession"]][:MAX_UNIPROT_HITS_SHOWN]
            names = ", ".join(f"{o['accession']} ({o.get('gene') or o.get('protein_name')})" for o in others)
            warnings.append(f"'{entry['query']}' matches several proteins; {chosen['accession']} ({chosen.get('gene')}) was used. Others: {names}. "
                            "Give the UniProt accession to choose another.")
        return chosen
    raise RuntimeError(f"no UniProt entry found for '{entry['query']}' in taxonomy {organism_id}; "
                       "check the spelling or give the UniProt accession")


def rcsb_candidates(http: "HttpCache", accession: str, protein_length: int | None, pdb_coverage: dict) -> list[dict]:
    """Experimental structures of a UniProt entry with their resolution and coverage of the protein."""
    body = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name",
                    "operator": "exact_match", "value": "UniProt"}},
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match", "value": accession}},
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_entry_info.resolution_combined", "operator": "exists"}},
            ],
        },
        "request_options": {
            "paginate": {"start": 0, "rows": MAX_PDB_CANDIDATES},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
        },
        "return_type": "entry",
    }
    data = http.post_json(RCSB_SEARCH, body, prefix="rcsb_search")
    ids = [hit.get("identifier") for hit in (data or {}).get("result_set") or [] if hit.get("identifier")]

    out = []
    for pdb_id in ids:
        entry = http.get_json(f"{RCSB_ENTRY}/{pdb_id}", prefix="rcsb_entry")
        if not entry:
            continue
        info = entry.get("rcsb_entry_info") or {}
        res_list = info.get("resolution_combined") or []
        resolution = float(res_list[0]) if res_list else None
        covered = pdb_coverage.get(str(pdb_id).upper())
        coverage = round(min(covered / float(protein_length), 1.0), 3) if covered and protein_length else None
        out.append({
            "pdb_id": pdb_id,
            "resolution": resolution,
            "title": (entry.get("struct") or {}).get("title") or "",
            "residues_in_entry": covered,
            "coverage": coverage,
        })
    return out


def choose_pdb(candidates: list[dict], max_resolution: float) -> dict | None:
    """The best resolution up to max_resolution among the entries that contain at least MIN_COVERAGE of the protein.
    If no entry has a known coverage, the best resolution of all of them."""
    within = [c for c in candidates if c.get("resolution") is not None and c["resolution"] <= max_resolution]
    known = [c for c in within if c.get("coverage") is not None]
    pool = [c for c in known if c["coverage"] >= MIN_COVERAGE] if known else within
    if not pool:
        return None
    pool.sort(key=lambda c: (c["resolution"], -(c.get("coverage") or 0.0)))
    return pool[0]


def pdb_entry_info(http: "HttpCache", pdb_id: str) -> dict:
    entry = http.get_json(f"{RCSB_ENTRY}/{pdb_id}", prefix="rcsb_entry") or {}
    info = entry.get("rcsb_entry_info") or {}
    res_list = info.get("resolution_combined") or []
    return {
        "pdb_id": pdb_id,
        "resolution": float(res_list[0]) if res_list else None,
        "title": (entry.get("struct") or {}).get("title") or "",
    }


def alphafold_structure(http: "HttpCache", accession: str, version: str, dest: Path) -> tuple[Path, str]:
    """The current AlphaFold model of a UniProt entry: the URL comes from the AlphaFold API, with the configured version as fallback."""
    api = http.get_json(AF_API.format(acc=accession), prefix="af_api")
    pdb_url = None
    if isinstance(api, list) and api:
        pdb_url = api[0].get("pdbUrl")
    if pdb_url:
        model = re.sub(r"\.pdb$", "", pdb_url.rsplit("/", 1)[-1])
        return http.download(pdb_url, dest, prefix="af_pdb"), model
    path = download_alphafold(http, accession, version, dest)
    return path, f"AF-{accession}-F1-model_{version}"


def resolve_one(http: "HttpCache", entry: dict, cfg: dict, struct_dir: Path, out_dir: Path,
                messages: list[str], warnings: list[str]) -> dict:
    pv = cfg.get("pocketvina") or {}
    struct_cfg = cfg.get("structure") or {}
    max_res = float(struct_cfg.get("max_resolution") or 2.0)
    prefer_pdb = bool(struct_cfg.get("prefer_pdb", True))
    af_version = str(struct_cfg.get("alphafold_version") or "v4")
    organism_id = int(cfg.get("organism_id") or 9606)
    model_experimental = str(pv.get("p2rank_model_experimental") or "default")
    model_alphafold = str(pv.get("p2rank_model_alphafold") or "alphafold")
    pid = entry["id"]

    note(messages, f"[{pid}] resolving '{entry['query']}' ({entry['kind']})")
    result: dict[str, Any] = {"id": pid, "query": entry["query"], "kind": entry["kind"], "uniprot": None}

    if entry["kind"] == "file":
        source_path = Path(entry["structure_file"])
        if source_path.suffix.lower() not in (".pdb", ".ent"):
            raise RuntimeError(f"structure file {source_path} must be in PDB format (.pdb); convert it first")
        dest = struct_dir / f"{pid}_LOCAL{source_path.suffix.lower()}"
        if source_path.resolve() != dest.resolve():
            shutil.copy2(source_path, dest)
        is_af = source_path.stem.upper().startswith("AF-")
        result.update(structure_source="local_file", raw_pdb=str(dest).replace("\\", "/"),
                      chosen={"pdb_id": None, "local_file": str(source_path).replace("\\", "/"), "resolution": None,
                              "title": "local structure file"},
                      p2rank_model=model_alphafold if is_af else model_experimental)
        note(messages, f"[{pid}] using the local structure file {source_path}")
        return result

    if entry["kind"] == "pdb":
        pdb_id = entry["pdb_id"]
        info = pdb_entry_info(http, pdb_id)
        if not info.get("title") and info.get("resolution") is None:
            raise RuntimeError(f"PDB entry {pdb_id} was not found")
        dest = struct_dir / f"{pid}_{pdb_id}.pdb"
        try:
            path = http.download(RCSB_PDB.format(pdb_id=pdb_id), dest, prefix="pdb")
        except Exception as exc:
            raise RuntimeError(f"no PDB-format file for {pdb_id} ({exc}); give a structure file instead") from exc
        result.update(structure_source="pdb", chosen=info, raw_pdb=str(path).replace("\\", "/"),
                      p2rank_model=model_experimental)
        note(messages, f"[{pid}] downloaded PDB {pdb_id}" + (f" ({info['resolution']} A)" if info.get("resolution") else ""))
        return result

    uniprot = uniprot_for(http, entry, organism_id, warnings)
    result["uniprot"] = uniprot
    acc = uniprot["accession"]
    note(messages, f"[{pid}] UniProt {acc}: {uniprot.get('protein_name') or 'unknown'} ({uniprot.get('length', '?')} residues)")

    chosen = None
    if prefer_pdb:
        cands = rcsb_candidates(http, acc, uniprot.get("length"), uniprot.get("pdb_coverage") or {})
        chosen = choose_pdb(cands, max_res)
        for c in cands:
            c["chosen"] = bool(chosen and c["pdb_id"] == chosen["pdb_id"])
        (out_dir / f"pdb_candidates_{pid}.json").write_text(json.dumps(cands, indent=2), encoding="utf-8")
        note(messages, f"[{pid}] {len(cands)} PDB entries found, {sum(1 for c in cands if c.get('resolution') is not None and c['resolution'] <= max_res)} up to {max_res} A")
        if not chosen:
            warnings.append(f"{pid}: no PDB structure up to {max_res} A that contains at least {round(100 * MIN_COVERAGE)}% of the protein; the AlphaFold model is used.")

    if chosen:
        pdb_id = chosen["pdb_id"]
        path = http.download(RCSB_PDB.format(pdb_id=pdb_id), struct_dir / f"{pid}_{pdb_id}.pdb", prefix="pdb")
        result.update(structure_source="pdb", chosen=chosen, raw_pdb=str(path).replace("\\", "/"),
                      p2rank_model=model_experimental)
        pct = f"{round(100 * chosen['coverage'])}% of the protein" if chosen.get("coverage") is not None else "coverage unknown"
        note(messages, f"[{pid}] selected PDB {pdb_id} ({chosen.get('resolution')} A, {pct}): {chosen.get('title')}")
        if re.search(r"mutant|mutation|variant", chosen.get("title") or "", re.I):
            warnings.append(f"{pid}: the selected PDB entry {pdb_id} is described as a mutant ('{chosen.get('title')}'). "
                            "Write another PDB ID in PROTEINS to choose a different structure.")
    else:
        path, model = alphafold_structure(http, acc, af_version, struct_dir / f"{pid}_{acc}_AF.pdb")
        result.update(structure_source="alphafold", chosen={"pdb_id": None, "alphafold": model, "resolution": None},
                      raw_pdb=str(path).replace("\\", "/"), p2rank_model=model_alphafold)
        note(messages, f"[{pid}] downloaded the AlphaFold model {model}")
    return result


def run_resolve(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    cache_dir = cfg_path(cfg, "cache_dir")
    out_dir = cfg_path(cfg, "output_dir")
    struct_dir = cfg_path(cfg, "structures_dir")
    http = HttpCache(cache_dir)

    resolved = []
    for entry in cfg.get("proteins") or []:
        try:
            resolved.append(resolve_one(http, entry, cfg, struct_dir, out_dir, messages, warnings))
        except Exception as exc:
            errors.append(f"{entry.get('id') or entry.get('query')}: {type(exc).__name__}: {exc}")
    summary = {"species": cfg.get("species"), "organism_id": cfg.get("organism_id"), "proteins": resolved}
    if not errors:
        SUMMARY_FILE.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY_FILE.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def finish(status: str, summary: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Resolve Protein Structures node complete.", f"Status: {status}"]
    for p in summary.get("proteins", []):
        up = (p.get("uniprot") or {}).get("accession") or "none"
        ch = p.get("chosen") or {}
        what = ch.get("pdb_id") or ch.get("alphafold") or ch.get("local_file") or "unknown"
        res = f", {ch['resolution']} A" if ch.get("resolution") is not None else ""
        lines.append(f"{p['id']}: UniProt {up}, {p.get('structure_source')} {what}{res}, P2Rank model {p.get('p2rank_model')}")
    lines.append(f"Proteins resolved: {len(summary.get('proteins', []))}")
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: protein_summary.json, the structure files, pdb_candidates_<protein>.json where PDB entries were searched, "
                     "resolve_protein_structures_manifest.json, resolve_protein_structures.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME,
                               "artifacts": [file_info(SUMMARY_FILE)] + [file_info(Path(p["raw_pdb"])) for p in summary.get("proteins", [])]})
    if status != "PASS":
        raise SystemExit("Protein structure resolution failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing required config file: {CONFIG_NAME}. Run the Validate Parameters node first.")
        finish("FAIL", {}, warnings, errors, messages)
    summary = run_resolve(messages, warnings, errors)
    for p in summary.get("proteins", []):
        if not Path(p.get("raw_pdb") or "").exists():
            errors.append(f"{p['id']}: the structure file was not written: {p.get('raw_pdb')}")
    finish("FAIL" if errors else "PASS", summary, warnings, errors, messages)


if __name__ == "__main__":
    main()