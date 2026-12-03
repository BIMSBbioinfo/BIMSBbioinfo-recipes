#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import re
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests
import yaml

TARGET_CONFIG_NAME = "target_lookup.yaml"
LOG_NAME = "pubchem_safety.log"
MANIFEST_NAME = "pubchem_safety_manifest.json"

ROOT = Path.cwd().resolve()

RANKED_COMPOUNDS = Path("runs/target_lookup/outputs/ranked_compounds.tsv")
ANALOGS = Path("runs/target_lookup/outputs/analogs.tsv")

EXPECTED_OUTPUTS = [
    Path("runs/target_lookup/outputs/pubchem_safety.tsv"),
    Path("runs/target_lookup/outputs/pubchem_safety.json"),
]

H_CODE_RE = re.compile(r"\bH[2-4]\d{2}(?:\+[2-4]\d{2})?\b")
SIGNAL_RE = re.compile(r"\b(Danger|Warning)\b", re.I)
TOX_HINT_RE = re.compile(r"\b(LD50|LC50|LDLo|LCLo|TDLo)\b", re.I)
CARCINOGEN_RE = re.compile(r"\b(IARC|NTP|EPA)\b", re.I)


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
        "Fetch PubChem Safety node complete.",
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
    raise SystemExit("PubChem safety annotation failed.")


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


def lcss_url(cid: int) -> str:
    return f"https://pubchem.ncbi.nlm.nih.gov/compound/{int(cid)}#datasheet=LCSS"


def ghs_url(cid: int) -> str:
    return f"https://pubchem.ncbi.nlm.nih.gov/compound/{int(cid)}#section=GHS-Classification"


def empty_safety(cid: int | None, status: str = "none") -> dict:
    return {
        "pubchem_cid": cid,
        "name": "",
        "signal_word": "",
        "h_codes": [],
        "hazard_summary": "",
        "toxicity_values": [],
        "carcinogen": "",
        "pictograms": [],
        "lcss_url": lcss_url(cid) if cid else "",
        "ghs_url": ghs_url(cid) if cid else "",
        "status": status,
    }


def safety_label(rec: dict) -> str:
    status = rec.get("status") or "none"

    if status == "no_cid":
        return "no PubChem CID"

    bits = []

    if rec.get("signal_word"):
        bits.append(str(rec["signal_word"]))

    codes = rec.get("h_codes") or []
    if codes:
        bits.append(", ".join(codes[:8]))

    if bits:
        return " | ".join(bits)

    if status == "lcss":
        return "LCSS (no GHS codes)"
    if status in {"none", ""}:
        return "no PubChem LCSS"

    return status.replace("_", " ")


def merge_safety(base: dict, extra: dict) -> dict:
    out = dict(base)

    if extra.get("name") and not out.get("name"):
        out["name"] = extra["name"]

    if extra.get("signal_word") and not out.get("signal_word"):
        out["signal_word"] = extra["signal_word"]

    codes = list(out.get("h_codes") or [])
    for code in extra.get("h_codes") or []:
        if code not in codes:
            codes.append(code)
    out["h_codes"] = codes

    if extra.get("hazard_summary") and (
        not out.get("hazard_summary")
        or len(extra["hazard_summary"]) > len(out.get("hazard_summary") or "")
    ):
        if out.get("hazard_summary"):
            out["hazard_summary"] = _clip("; ".join([out["hazard_summary"], extra["hazard_summary"]]), 280)
        else:
            out["hazard_summary"] = extra["hazard_summary"]

    tox = list(out.get("toxicity_values") or [])
    for item in extra.get("toxicity_values") or []:
        if item not in tox:
            tox.append(item)
    out["toxicity_values"] = tox[:6]

    if extra.get("carcinogen") and not out.get("carcinogen"):
        out["carcinogen"] = extra["carcinogen"]

    pics = list(out.get("pictograms") or [])
    for pic in extra.get("pictograms") or []:
        if pic not in pics:
            pics.append(pic)
    out["pictograms"] = pics

    return out


def parse_safety_record(cid: int, data: dict, source: str = "lcss") -> dict:
    rec = empty_safety(cid, status="none")
    record = (data or {}).get("Record") or {}
    rec["name"] = record.get("RecordTitle") or ""

    sections = record.get("Section") or []
    if not sections:
        return rec

    texts: list[str] = []
    headings: list[str] = []
    pictograms: list[str] = []

    _walk_sections(sections, texts, headings, pictograms)

    signal = ""
    for text in texts:
        m = SIGNAL_RE.search(text)
        if m:
            word = m.group(1).title()
            if word in {"Danger", "Warning"}:
                signal = word
                if word == "Danger":
                    break

    rec["signal_word"] = signal
    rec["pictograms"] = pictograms[:8]

    codes: list[str] = []
    for text in texts + headings:
        for code in H_CODE_RE.findall(text):
            if code not in codes:
                codes.append(code)
    rec["h_codes"] = codes[:20]

    statements = []
    for text in texts:
        if H_CODE_RE.search(text) and len(text) > 8:
            statements.append(_clip(text, 160))
        if len(statements) >= 4:
            break
    rec["hazard_summary"] = _clip("; ".join(statements), 280)

    tox: list[str] = []
    for text in texts:
        if TOX_HINT_RE.search(text):
            clipped = _clip(text, 140)
            if clipped not in tox:
                tox.append(clipped)
        if len(tox) >= 4:
            break
    rec["toxicity_values"] = tox

    for text in texts:
        if CARCINOGEN_RE.search(text) and ("carcin" in text.lower() or "IARC" in text or "NTP" in text):
            rec["carcinogen"] = _clip(text, 180)
            break

    has_ghs = bool(rec["signal_word"] or rec["h_codes"])
    has_lcss_tree = any("GHS" in h or "Hazard" in h or "Safety" in h for h in headings)

    if source == "lcss" and (has_ghs or has_lcss_tree or rec["toxicity_values"]):
        rec["status"] = "lcss"
    elif has_ghs:
        rec["status"] = "ghs_only"
    elif rec["toxicity_values"] or rec["carcinogen"]:
        rec["status"] = "tox_only"

    return rec


def _walk_sections(
    sections: list,
    texts: list[str],
    headings: list[str],
    pictograms: list[str],
) -> None:
    for section in sections:
        heading = (section.get("TOCHeading") or section.get("Heading") or "").strip()
        if heading:
            headings.append(heading)

        for info in section.get("Information") or []:
            name = (info.get("Name") or "").strip()
            if name:
                texts.append(name)

            value = info.get("Value") or {}

            for sws in value.get("StringWithMarkup") or []:
                text = (sws.get("String") or "").strip()
                if text:
                    texts.append(re.sub(r"<[^>]+>", "", text))

                for mark in sws.get("Markup") or []:
                    extra = (mark.get("Extra") or "").strip()
                    if extra and extra not in pictograms and not extra.startswith("CID-"):
                        pictograms.append(extra)

            for num in value.get("Number") or []:
                texts.append(str(num))

        _walk_sections(section.get("Section") or [], texts, headings, pictograms)


def _clip(text: str, n: int) -> str:
    text = re.sub(r"\s+", " ", text).strip()
    if len(text) <= n:
        return text
    return text[: n - 3] + "..."


class PubchemClient:
    PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
    PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view"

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

    def _cached(self, prefix: str, payload: dict, fetch) -> Any:
        cache_file = self.cache_dir / _cache_name(prefix, payload)
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

        data = fetch()
        cache_file.write_text(json.dumps(data), encoding="utf-8")
        time.sleep(self.pause)
        return data

    def annotation(self, cid: int, heading: str | None = None, toc: str | None = None) -> dict:
        try:
            cid_i = int(cid)
        except (TypeError, ValueError):
            return {}

        params: dict[str, str] = {}
        if toc:
            params["toc"] = toc
        elif heading:
            params["heading"] = heading

        data = self._cached(
            "pugview",
            {"cid": cid_i, "h": heading or "", "t": toc or ""},
            lambda: self._get(f"{self.PUG_VIEW}/data/compound/{cid_i}/JSON", params or None),
        )

        if not data or data.get("Fault"):
            return {}

        return data if isinstance(data, dict) else {}

    def safety_for_cid(self, cid: int | None) -> dict:
        if cid is None or cid == "":
            return empty_safety(None, status="no_cid")

        try:
            cid_i = int(cid)
        except (TypeError, ValueError):
            return empty_safety(None, status="no_cid")

        lcss = self.annotation(cid_i, toc="LCSS TOC")
        rec = parse_safety_record(cid_i, lcss)

        if rec["status"] == "lcss":
            return rec

        ghs = self.annotation(cid_i, heading="GHS Classification")
        rec = merge_safety(rec, parse_safety_record(cid_i, ghs, source="ghs"))

        if rec["h_codes"] or rec["signal_word"]:
            rec["status"] = "ghs_only"

        if not rec["toxicity_values"]:
            tox = self.annotation(cid_i, heading="Non-Human Toxicity Values")
            rec = merge_safety(rec, parse_safety_record(cid_i, tox, source="tox"))

        if rec["h_codes"] or rec["signal_word"] or rec["toxicity_values"] or rec["carcinogen"]:
            if rec["status"] == "none":
                rec["status"] = "ghs_only" if (rec["h_codes"] or rec["signal_word"]) else "tox_only"
            return rec

        return empty_safety(cid_i, status="none")


def _cid(value) -> int | None:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None

    text = str(value).strip()
    if not text or text.lower() in {"nan", "none"}:
        return None

    try:
        return int(float(text))
    except (TypeError, ValueError):
        return None


def flatten_row(rec: dict, compound: str, source: str, chembl_id: str) -> dict:
    return {
        "compound": compound,
        "source": source,
        "chembl_id": chembl_id,
        "pubchem_cid": rec.get("pubchem_cid") or "",
        "status": rec.get("status") or "none",
        "signal_word": rec.get("signal_word") or "",
        "h_codes": "; ".join(rec.get("h_codes") or []),
        "hazard_summary": rec.get("hazard_summary") or "",
        "toxicity_values": " | ".join(rec.get("toxicity_values") or []),
        "carcinogen": rec.get("carcinogen") or "",
        "pictograms": "; ".join(rec.get("pictograms") or []),
        "safety_label": safety_label(rec),
        "lcss_url": rec.get("lcss_url") or "",
        "ghs_url": rec.get("ghs_url") or "",
    }


def write_skipped_safety(reason: str) -> None:
    output_dir = Path("runs/target_lookup/outputs")
    output_dir.mkdir(parents=True, exist_ok=True)

    tsv_path = output_dir / "pubchem_safety.tsv"
    json_path = output_dir / "pubchem_safety.json"

    tsv_path.write_text(
        "compound\tsource\tchembl_id\tpubchem_cid\tstatus\tsignal_word\th_codes\t"
        "hazard_summary\ttoxicity_values\tcarcinogen\tpictograms\tsafety_label\tlcss_url\tghs_url\n",
        encoding="utf-8",
    )

    write_json(
        json_path,
        {
            "status": "skipped",
            "reason": reason,
            "n_rows": 0,
            "n_unique_cids": 0,
            "n_lcss": 0,
            "n_ghs_only": 0,
            "n_none": 0,
            "n_no_cid": 0,
            "records": [],
        },
    )


def run_pubchem_safety(config_path: str | Path, messages: list[str]) -> None:
    config = load_config(config_path)
    paths = config.get("paths") or {}

    output_dir = ensure_dir(resolve_path(paths.get("output_dir", "runs/target_lookup/outputs")))
    cache_dir = resolve_path(paths.get("cache_dir", "shared/cache"))

    ranked_path = output_dir / "ranked_compounds.tsv"
    analog_path = output_dir / "analogs.tsv"
    top_n = int((config.get("ranking") or {}).get("top_n_table", 25))

    ranked = pd.read_csv(ranked_path, sep="\t")
    analogs = pd.read_csv(analog_path, sep="\t") if analog_path.exists() else pd.DataFrame()

    jobs: list[tuple[str, str, str, int | None]] = []
    seen_cid: set[int] = set()

    for _, row in ranked.head(top_n).iterrows():
        cid = _cid(row.get("pubchem_cid"))
        name = str(row.get("compound") or row.get("molecule_chembl_id") or "")
        chembl_id = str(row.get("molecule_chembl_id") or "")
        jobs.append((name, "ranked", chembl_id, cid))
        if cid:
            seen_cid.add(cid)

    for _, row in analogs.iterrows():
        cid = _cid(row.get("pubchem_cid"))
        name = str(row.get("compound") or row.get("chembl_id") or "")
        chembl_id = str(row.get("chembl_id") or "")
        jobs.append((name, "analog", chembl_id, cid))
        if cid:
            seen_cid.add(cid)

    pubchem = PubchemClient(cache_dir=cache_dir, pause=0.4)
    by_cid: dict[int, dict] = {}
    unique_cids = sorted(seen_cid)

    note(messages, f"PubChem safety lookup for {len(unique_cids)} unique CIDs across {len(jobs)} rows.")

    for i, cid in enumerate(unique_cids, start=1):
        rec = pubchem.safety_for_cid(cid)
        by_cid[cid] = rec

        if i == 1 or i % 10 == 0 or i == len(unique_cids):
            note(messages, f"{i}/{len(unique_cids)} CID {cid}: {rec.get('status')} - {safety_label(rec)}")

    rows = []
    json_rows = []

    for name, source, chembl_id, cid in jobs:
        rec = by_cid.get(cid) if cid else empty_safety(None, status="no_cid")
        rec = dict(rec)
        rec["compound"] = name
        rec["source"] = source
        rec["chembl_id"] = chembl_id

        rows.append(flatten_row(rec, name, source, chembl_id))
        json_rows.append(rec)

    df = pd.DataFrame(rows)

    tsv_path = output_dir / "pubchem_safety.tsv"
    json_path = output_dir / "pubchem_safety.json"

    df.to_csv(tsv_path, sep="\t", index=False)

    n_lcss = int((df["status"] == "lcss").sum()) if not df.empty else 0
    n_ghs = int((df["status"] == "ghs_only").sum()) if not df.empty else 0
    n_none = int((df["status"] == "none").sum()) if not df.empty else 0
    n_nocid = int((df["status"] == "no_cid").sum()) if not df.empty else 0

    summary = {
        "n_rows": len(df),
        "n_unique_cids": len(unique_cids),
        "n_lcss": n_lcss,
        "n_ghs_only": n_ghs,
        "n_none": n_none,
        "n_no_cid": n_nocid,
        "note": (
            "PubChem LCSS/GHS is aggregated SDS text. Missing annotation is not evidence "
            "that a compound is non-toxic. Safety is not used in the ranking score."
        ),
        "records": json_rows,
    }

    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    note(messages, f"Wrote {tsv_path} (n={len(df)})")
    note(messages, f"Wrote {json_path}")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []

    resolved = read_json("resolved_parameters.json")
    fetch_pubchem_safety = as_bool(resolved.get("fetch_pubchem_safety"), True)

    if not fetch_pubchem_safety:
        reason = "FETCH_PUBCHEM_SAFETY is false."
        write_skipped_safety(reason)

        manifest = {
            "status": "skipped",
            "reason": reason,
            "artifacts": [file_info(path) for path in EXPECTED_OUTPUTS],
        }
        write_json(MANIFEST_NAME, manifest)

        log_lines = [
            "Fetch PubChem Safety node complete.",
            "Status: SKIPPED",
            f"Reason: {reason}",
            "Outputs written: pubchem_safety.tsv, pubchem_safety.json, pubchem_safety_manifest.json.",
        ]

        Path(LOG_NAME).write_text("\n".join(log_lines) + "\n", encoding="utf-8")
        print("\n".join(log_lines))
        return

    target_config = Path(TARGET_CONFIG_NAME)

    if not target_config.exists():
        errors.append(f"Missing required config file: {TARGET_CONFIG_NAME}")

    if not RANKED_COMPOUNDS.exists():
        errors.append(f"Missing required ranked compounds table: {RANKED_COMPOUNDS}")

    if not ANALOGS.exists():
        warnings.append(f"Missing analog table: {ANALOGS}. Safety annotation will use ranked compounds only.")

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
        fail(errors, warnings)

    try:
        run_pubchem_safety(TARGET_CONFIG_NAME, messages)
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

    safety_summary = read_json("runs/target_lookup/outputs/pubchem_safety.json")
    artifacts = [file_info(path) for path in EXPECTED_OUTPUTS]

    manifest = {
        "status": "pass",
        "implementation": "self-contained node with inlined PubChem safety annotation logic",
        "config": TARGET_CONFIG_NAME,
        "log": LOG_NAME,
        "artifacts": artifacts,
    }
    write_json(MANIFEST_NAME, manifest)

    safety_rows = count_tsv_rows(Path("runs/target_lookup/outputs/pubchem_safety.tsv"))

    log_lines = [
        "Fetch PubChem Safety node complete.",
        "Status: PASS",
        f"Safety table rows: {safety_rows}",
        f"Unique PubChem CIDs queried: {safety_summary.get('n_unique_cids', 'unknown')}",
        f"LCSS annotations: {safety_summary.get('n_lcss', 'unknown')}",
        f"GHS-only annotations: {safety_summary.get('n_ghs_only', 'unknown')}",
        f"No PubChem safety annotation: {safety_summary.get('n_none', 'unknown')}",
        f"Rows without PubChem CID: {safety_summary.get('n_no_cid', 'unknown')}",
        f"Warnings: {len(warnings)}",
        "Errors: 0",
        "Outputs written: pubchem_safety.tsv, pubchem_safety.json, pubchem_safety_manifest.json, pubchem_safety.log.",
    ]

    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)

    Path(LOG_NAME).write_text("\n".join(messages + [""] + log_lines) + "\n", encoding="utf-8")
    print("\n".join(log_lines))


if __name__ == "__main__":
    main()