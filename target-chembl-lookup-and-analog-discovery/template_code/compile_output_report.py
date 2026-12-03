#!/usr/bin/env python3
from __future__ import annotations

import csv
import html
import json
from pathlib import Path


OUTPUT_DIR = Path("runs/target_lookup/outputs")
FIGURES_DIR = Path("runs/target_lookup/figures")

REPORT_MD = Path("target_chembl_lookup_summary.md")
REPORT_HTML = Path("target_chembl_lookup_summary.html")
LEDGER_JSON = Path("artifact_ledger.json")

ARTIFACTS = {
    OUTPUT_DIR / "ranked_compounds.tsv": "Full ranked ChEMBL parent compound table.",
    OUTPUT_DIR / "ranked_compounds_top.tsv": "Top ranked ChEMBL compounds used for compact reporting.",
    OUTPUT_DIR / "run_summary.json": "Target resolution, filtering, ranking, and top-compound summary.",
    OUTPUT_DIR / "target_resolution.json": "Resolved ChEMBL target metadata.",
    OUTPUT_DIR / "structures_top.json": "SVG structures for top ranked target compounds.",
    OUTPUT_DIR / "analogs.tsv": "Structural analog table from ChEMBL and PubChem candidate searches.",
    OUTPUT_DIR / "analog_summary.json": "Analog search summary and query metadata.",
    OUTPUT_DIR / "query_compound.json": "Resolved compound used as the analog-search query.",
    OUTPUT_DIR / "analog_structures.json": "SVG structures for discovered analog compounds.",
    OUTPUT_DIR / "pubchem_safety.tsv": "PubChem PUG-View safety and toxicity annotation table.",
    OUTPUT_DIR / "pubchem_safety.json": "Structured PubChem safety annotation summary.",
    FIGURES_DIR / "pchembl_distribution.png": "pChEMBL distribution for ranked target compounds.",
    FIGURES_DIR / "pchembl_distribution.svg": "pChEMBL distribution figure in SVG format.",
    FIGURES_DIR / "analog_similarity.png": "Analog similarity distribution figure.",
    FIGURES_DIR / "analog_similarity.svg": "Analog similarity distribution figure in SVG format.",
}


def read_json(path: str | Path) -> dict:
    file_path = Path(path)
    if not file_path.exists():
        return {}
    return json.loads(file_path.read_text(encoding="utf-8"))


def write_json(path: str | Path, data) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def read_tsv(path: str | Path, limit: int | None = None) -> list[dict[str, str]]:
    file_path = Path(path)
    if not file_path.exists():
        return []

    rows = []
    with file_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(dict(row))
            if limit is not None and len(rows) >= limit:
                break
    return rows


def count_tsv_rows(path: str | Path) -> int:
    file_path = Path(path)
    if not file_path.exists():
        return 0
    with file_path.open("r", encoding="utf-8") as handle:
        line_count = sum(1 for _ in handle)
    return max(line_count - 1, 0)


def artifact_ledger() -> list[dict]:
    ledger = []
    for path, description in ARTIFACTS.items():
        ledger.append(
            {
                "file": str(path).replace("\\", "/"),
                "exists": path.exists(),
                "bytes": path.stat().st_size if path.exists() else 0,
                "description": description,
            }
        )
    return ledger


def table_html(rows: list[dict[str, str]], columns: list[str]) -> str:
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(col)}</th>" for col in columns)
    body = []
    for row in rows:
        cells = "".join(f"<td>{html.escape(str(row.get(col, '')))}</td>" for col in columns)
        body.append(f"<tr>{cells}</tr>")

    return f"<table><thead><tr>{header}</tr></thead><tbody>{''.join(body)}</tbody></table>"


def figure_html(path: Path, alt: str) -> str:
    if not path.exists():
        return ""
    return f'<figure><img src="{html.escape(str(path).replace("\\\\", "/"))}" alt="{html.escape(alt)}"><figcaption>{html.escape(alt)}</figcaption></figure>'


def main() -> None:
    warnings = []
    errors = []

    required = [
        OUTPUT_DIR / "ranked_compounds.tsv",
        OUTPUT_DIR / "run_summary.json",
        OUTPUT_DIR / "analogs.tsv",
        OUTPUT_DIR / "analog_summary.json",
        OUTPUT_DIR / "pubchem_safety.tsv",
        OUTPUT_DIR / "pubchem_safety.json",
    ]

    for path in required:
        if not path.exists():
            errors.append(f"Missing required input artifact: {path}")

    if errors:
        print(
            "\n".join(
                [
                    "Compile Output Report node complete.",
                    "Status: FAIL",
                    f"Warnings: {len(warnings)}",
                    f"Errors: {len(errors)}",
                    "Error details:",
                    *[f"- {error}" for error in errors],
                ]
            )
        )
        raise SystemExit("Output report compilation failed.")

    run_summary = read_json(OUTPUT_DIR / "run_summary.json")
    analog_summary = read_json(OUTPUT_DIR / "analog_summary.json")
    safety_summary = read_json(OUTPUT_DIR / "pubchem_safety.json")
    query_compound = read_json(OUTPUT_DIR / "query_compound.json")

    ranked_rows = read_tsv(OUTPUT_DIR / "ranked_compounds.tsv", limit=20)
    analog_rows = read_tsv(OUTPUT_DIR / "analogs.tsv", limit=20)
    safety_rows = read_tsv(OUTPUT_DIR / "pubchem_safety.tsv", limit=20)

    ranked_count = count_tsv_rows(OUTPUT_DIR / "ranked_compounds.tsv")
    analog_count = count_tsv_rows(OUTPUT_DIR / "analogs.tsv")
    safety_count = count_tsv_rows(OUTPUT_DIR / "pubchem_safety.tsv")

    ledger = artifact_ledger()
    write_json(LEDGER_JSON, ledger)

    target = run_summary.get("target") or {}
    query = run_summary.get("query") or {}
    top = run_summary.get("top_compound") or {}

    ranked_columns = [
        "rank",
        "compound",
        "molecule_chembl_id",
        "pubchem_cid",
        "activity_type",
        "activity_value",
        "pchembl",
        "mechanism",
        "selectivity",
    ]

    analog_columns = [
        "compound",
        "chembl_id",
        "pubchem_cid",
        "similarity",
        "properties",
        "known_bioactivity",
        "target",
        "sources",
    ]

    safety_columns = [
        "compound",
        "source",
        "chembl_id",
        "pubchem_cid",
        "status",
        "safety_label",
    ]

    summary_md = "\n".join(
        [
            "# Target ChEMBL Lookup Summary",
            "",
            f"- Target query: {query.get('target', 'none')}",
            f"- Resolved target: {target.get('pref_name', 'unknown')}",
            f"- ChEMBL target ID: {target.get('target_chembl_id', 'unknown')}",
            f"- Species: {query.get('species', 'unknown')}",
            f"- Mechanism filter: {query.get('mechanism') or 'none'}",
            f"- Activities downloaded: {run_summary.get('n_activities_downloaded', 'unknown')}",
            f"- Activities kept: {run_summary.get('n_activities_kept', 'unknown')}",
            f"- Ranked parent compounds: {run_summary.get('n_ranked', ranked_count)}",
            f"- Top compound: {top.get('compound') or 'none'} ({top.get('molecule_chembl_id') or 'none'})",
            f"- Analog query compound: {query_compound.get('name') or 'unknown'}",
            f"- Analog rows above threshold: {analog_summary.get('n_above_threshold', analog_count)}",
            f"- Safety table rows: {safety_count}",
            f"- PubChem LCSS annotations: {safety_summary.get('n_lcss', 'unknown')}",
            f"- PubChem GHS-only annotations: {safety_summary.get('n_ghs_only', 'unknown')}",
            f"- Missing PubChem safety annotations: {safety_summary.get('n_none', 'unknown')}",
            "",
            "Safety note: PubChem LCSS/GHS annotations are aggregated safety-document text. Missing annotation is not evidence that a compound is safe.",
            "",
        ]
    )

    REPORT_MD.write_text(summary_md, encoding="utf-8")

    ledger_rows = [
        {
            "file": item["file"],
            "exists": str(item["exists"]),
            "bytes": str(item["bytes"]),
            "description": item["description"],
        }
        for item in ledger
    ]

    html_doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Target ChEMBL Lookup Summary</title>
<style>
body {{ font-family: Arial, Helvetica, sans-serif; margin: 2rem; color: #222; line-height: 1.45; }}
h1, h2 {{ line-height: 1.2; }}
table {{ border-collapse: collapse; width: 100%; margin: 0.75rem 0 1.5rem; font-size: 0.9rem; }}
th, td {{ border: 1px solid #ddd; padding: 0.45rem 0.55rem; vertical-align: top; }}
th {{ background: #f4f6f8; text-align: left; }}
img {{ max-width: 100%; height: auto; border: 1px solid #ddd; }}
figure {{ margin: 1rem 0 1.5rem; }}
figcaption {{ color: #555; font-size: 0.9rem; margin-top: 0.25rem; }}
.note {{ border-left: 4px solid #b36b00; background: #fff8e6; padding: 0.65rem 0.8rem; }}
.grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 1rem; }}
.metric {{ border: 1px solid #ddd; padding: 0.8rem; }}
.metric b {{ display: block; font-size: 1.4rem; }}
</style>
</head>
<body>
<h1>Target ChEMBL Lookup Summary</h1>
<p>Resolved target: <b>{html.escape(str(target.get('pref_name', 'unknown')))}</b> ({html.escape(str(target.get('target_chembl_id', 'unknown')))})</p>
<div class="grid">
  <div class="metric"><b>{html.escape(str(ranked_count))}</b> ranked compounds</div>
  <div class="metric"><b>{html.escape(str(analog_count))}</b> analog rows</div>
  <div class="metric"><b>{html.escape(str(safety_count))}</b> safety rows</div>
  <div class="metric"><b>{html.escape(str(safety_summary.get('n_lcss', 'unknown')))}</b> LCSS annotations</div>
</div>
<p class="note">PubChem LCSS/GHS annotations are aggregated safety-document text. Missing annotation is not evidence that a compound is safe.</p>

<h2>Figures</h2>
{figure_html(FIGURES_DIR / "pchembl_distribution.png", "pChEMBL distribution for ranked target compounds")}
{figure_html(FIGURES_DIR / "analog_similarity.png", "RDKit Morgan/Tanimoto similarity distribution for analogs")}

<h2>Top Ranked Compounds</h2>
{table_html(ranked_rows, ranked_columns)}

<h2>Top Structural Analogs</h2>
{table_html(analog_rows, analog_columns)}

<h2>Safety Snapshot</h2>
{table_html(safety_rows, safety_columns)}

<h2>Artifact Ledger</h2>
{table_html(ledger_rows, ["file", "exists", "bytes", "description"])}
</body>
</html>
"""
    REPORT_HTML.write_text(html_doc, encoding="utf-8")

    log_lines = [
        "Compile Output Report node complete.",
        "Status: PASS",
        f"Resolved target: {target.get('pref_name', 'unknown')}",
        f"ChEMBL target ID: {target.get('target_chembl_id', 'unknown')}",
        f"Ranked compound rows: {ranked_count}",
        f"Analog rows: {analog_count}",
        f"Safety rows: {safety_count}",
        f"Artifacts in ledger: {len(ledger)}",
        f"Warnings: {len(warnings)}",
        "Errors: 0",
        f"Outputs written: {LEDGER_JSON}, {REPORT_MD}, {REPORT_HTML}.",
    ]

    print("\n".join(log_lines))


if __name__ == "__main__":
    main()