#!/usr/bin/env python3
from __future__ import annotations

import base64
import csv
import html
import json
from pathlib import Path
from typing import Any

import yaml

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
REPORT_TITLE = "Multi-pocket docking with PocketVina"
REPORT_NAME = "docking_report.html"
FIGURE_NAMES = (("affinity_ranking", "Predicted affinity of each molecule"),
                ("pocket_scores", "Best score of each molecule in each pocket"),
                ("efficiency_vs_score", "Ligand efficiency against score"),
                ("contacts", "Residues in contact with each molecule"))
MANIFESTS = ("validation_manifest.json", "resolve_protein_structures_manifest.json", "prepare_receptors_manifest.json",
             "resolve_molecules_manifest.json", "run_multi_pocket_docking_manifest.json", "rank_docking_results_manifest.json",
             "extract_residue_contacts_manifest.json", "generate_docking_plots_manifest.json")

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "compile_output_report.log"
MANIFEST_NAME = "compile_output_report_manifest.json"

STYLE = """
body { font-family: Arial, Helvetica, sans-serif; max-width: 1050px; margin: 2em auto; padding: 0 1em; color: #222; line-height: 1.45; }
h1 { margin-bottom: 0.2em; } h2 { border-bottom: 1px solid #ccc; padding-bottom: 0.2em; margin-top: 2em; } h3 { margin-top: 1.6em; }
table { border-collapse: collapse; margin: 0.6em 0 1em 0; font-size: 0.9em; }
th, td { border: 1px solid #bbb; padding: 4px 8px; text-align: left; vertical-align: top; }
th { background: #f0f0f0; } td.flag { background: #fde2e2; font-weight: bold; }
.cards { display: flex; flex-wrap: wrap; gap: 12px; } .card { border: 1px solid #ccc; border-radius: 6px; padding: 8px 14px; min-width: 130px; }
.card .value { font-size: 1.5em; font-weight: bold; } .notes { background: #fff6e0; border: 1px solid #e6c36a; padding: 6px 14px; border-radius: 6px; }
.figures { display: flex; flex-wrap: wrap; gap: 14px; } figure { margin: 0; } figure img { max-width: 100%; border: 1px solid #ddd; }
figcaption { font-size: 0.85em; color: #555; } nav a { margin-right: 12px; } .small { color: #666; font-size: 0.85em; }
"""


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def file_info(path: Path) -> dict:
    return {"file": str(path).replace("\\", "/"), "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else 0}


def load_config(path: str) -> dict[str, Any]:
    return yaml.safe_load((Path.cwd() / path).read_text(encoding="utf-8")) or {}


def read_table(path: Path, delimiter: str = "\t") -> list[dict]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def esc(value: Any) -> str:
    return html.escape("" if value is None else str(value))


def table(headers: list[str], rows: list[list[Any]], flags: set[tuple[int, int]] | None = None, raw: set[int] | None = None) -> str:
    out = ["<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in headers) + "</tr>"]
    for i, row in enumerate(rows):
        cells = []
        for j, cell in enumerate(row):
            cls = ' class="flag"' if flags and (i, j) in flags else ""
            cells.append(f"<td{cls}>{cell if raw and j in raw else esc(cell)}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    return "".join(out) + "</table>"


def image(path: Path, caption: str, width: int = 520) -> str:
    if not path.exists():
        return ""
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f'<figure><img src="data:image/png;base64,{data}" alt="{esc(caption)}" width="{width}"><figcaption>{esc(caption)}</figcaption></figure>'


def link(url: str, text: str) -> str:
    return f'<a href="{esc(url)}">{esc(text)}</a>'


def structure_cell(p: dict) -> str:
    ch = p.get("chosen") or {}
    if ch.get("pdb_id"):
        return link(f"https://www.rcsb.org/structure/{ch['pdb_id']}", f"PDB {ch['pdb_id']}")
    if ch.get("alphafold"):
        acc = (p.get("uniprot") or {}).get("accession")
        return link(f"https://alphafold.ebi.ac.uk/entry/{acc}", ch["alphafold"]) if acc else esc(ch["alphafold"])
    return esc(ch.get("local_file") or "file")


def run_report(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    out_dir = Path.cwd() / cfg["paths"]["output_dir"]
    figures_dir = Path.cwd() / cfg["paths"]["figures_dir"]
    report_path = out_dir / REPORT_NAME

    summary = json.loads((out_dir / "protein_summary.json").read_text(encoding="utf-8"))
    ranking = read_table(out_dir / "docking_ranking.tsv")
    fingerprint = read_table(out_dir / "contact_fingerprint.tsv")
    ligands = read_table(out_dir / "ligands.tsv")
    ranking_summary = json.loads((out_dir / "ranking_summary.json").read_text(encoding="utf-8")) if (out_dir / "ranking_summary.json").exists() else {}
    proteins = summary.get("proteins", [])
    pv = cfg.get("pocketvina") or {}

    # Notes: the warnings of every earlier node, and what the results themselves call for
    notes: list[str] = []
    for name in MANIFESTS:
        for path in (Path.cwd() / name, out_dir / name):
            if path.exists():
                for w in json.loads(path.read_text(encoding="utf-8")).get("warnings") or []:
                    notes.append(f"{name.replace('_manifest.json', '').replace('_', ' ')}: {w}")
                break
    n_valid = sum(1 for r in ranking if r.get("pb_valid") == "True")
    n_invalid = sum(1 for r in ranking if r.get("pb_valid") == "False")
    notes = list(dict.fromkeys(notes))                       # the ranking step already warns about an invalid best pose

    # Sections
    cards = [(len(proteins), "proteins"), (len(ligands), "molecules"), (len(ranking), "pairs docked"),
             (f"{n_valid} of {n_valid + n_invalid}" if n_valid + n_invalid else "not checked", "best poses valid (PoseBusters)"), (len(notes), "notes")]
    cards_html = "".join(f'<div class="card"><div class="value">{esc(v)}</div>{esc(t)}</div>' for v, t in cards)
    notes_html = ("<p>No warnings were recorded by the earlier steps.</p>" if not notes
                  else '<div class="notes"><ul>' + "".join(f"<li>{esc(n)}</li>" for n in notes) + "</ul></div>")

    protein_rows = []
    for p in proteins:
        s = (ranking_summary.get("proteins") or {}).get(p["id"]) or {}
        acc = (p.get("uniprot") or {}).get("accession")
        res = (p.get("chosen") or {}).get("resolution")
        prep = (p.get("prepared") or {}).get("chain_selection") or {}
        protein_rows.append([p["id"], link(f"https://www.uniprot.org/uniprotkb/{acc}", acc) if acc else "", structure_cell(p),
                             f"{res} A" if res else "", p.get("structure_source"), prep.get("trimmed_to_chain") or "all",
                             s.get("pockets_docked", "")])
    molecule_rows = []
    for m in ligands:
        cid = m.get("pubchem_cid")
        chembl = m.get("chembl_id")
        molecule_rows.append([m["molecule_name"], m.get("query_name"), m.get("source"), m.get("rdkit_mw"), m.get("rdkit_logp"), m.get("rdkit_n_heavy"),
                              link(f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}", cid) if cid else "",
                              link(f"https://www.ebi.ac.uk/chembl/compound_report_card/{chembl}/", chembl) if chembl else ""])
    settings = [["Species", f"{cfg.get('species')} (taxonomy {cfg.get('organism_id')})"],
                ["Pockets docked per protein", f"up to {pv.get('top_pockets')} (P2Rank), box {pv.get('size_x')} A"],
                ["Docking engine", "PocketVina (QuickVina2-GPU), seed " + str(pv.get("seed"))],
                ["Physical validity check", "PoseBusters on the best pose of every pair" if pv.get("posebusters") else "off"],
                ["Contact cutoffs", f"hydrogen bond 3.5 A, hydrophobic {(cfg.get('contacts') or {}).get('cutoff_a')} A (distance only)"]]

    sections = []
    n_images = 0
    for p in proteins:
        pid = p["id"]
        rows = sorted((r for r in ranking if r["protein"] == pid), key=lambda r: int(float(r["rank"])))
        flags = {(i, 6) for i, r in enumerate(rows) if r.get("pb_valid") == "False"}
        rank_rows = [[r["rank"], r["molecule_name"], r["vina"], r["ligand_efficiency"], r["best_pocket"], r.get("pocket_gap"),
                      {"True": "valid", "False": "invalid"}.get(r.get("pb_valid"), "not checked"), r.get("rank_valid_only")] for r in rows]
        fp_rows = [[f["molecule_name"], f["pocket"], f["n_hbond"], f["hbond_residues"], f["n_hydrophobic"], f["hydrophobic_residues"]]
                   for f in fingerprint if f["protein"] == pid]
        figs = []
        for stem, caption in FIGURE_NAMES:
            tag = image(figures_dir / f"{stem}_{pid}.png", caption)
            n_images += 1 if tag else 0
            figs.append(tag)
        sections.append(
            f'<h3 id="p-{esc(pid)}">{esc(pid)}</h3>'
            + table(["rank", "molecule", "Vina score (kcal/mol)", "ligand efficiency", "best pocket", "pocket gap (kcal/mol)", "PoseBusters", "rank among valid"],
                    rank_rows, flags)
            + '<p class="small">Pocket gap: the best pocket score minus the mean of the best scores in the other pockets; more negative means a stronger preference '
              'for the best pocket. Shaded: the best pose failed the PoseBusters check.</p>'
            + '<div class="figures">' + "".join(figs) + "</div>"
            + "<h3>Contacts of the best poses</h3>"
            + table(["molecule", "pocket", "H-bonds", "H-bond residues (distance)", "hydrophobic contacts", "closest hydrophobic residues (up to 8)"], fp_rows))

    files = [("docking_results.html", "Interactive 3D page of all poses"), ("docking_ranking.tsv", "Ranked table"),
             ("docking_pairs.tsv", "Best pose of every protein x molecule pair"), ("docking_modes.csv", "Every pose"),
             ("contacts.tsv", "Every contact"), ("contact_fingerprint.tsv", "Contacts per pose"), ("docking_pocket_scores.tsv", "Best score in every pocket"),
             ("best_poses.zip", "Best pose of every pair as SDF files"), ("best_poses/", "The same poses as a folder of SDF files"), ("ligands.tsv", "The molecules that were docked")]
    files_html = "<ul>" + "".join(f"<li>{link(name, name)}: {esc(text)}</li>" for name, text in files if (out_dir / name.rstrip('/')).exists()) + "</ul>"

    how_to = ("<ul><li>The Vina score is a predicted binding score in kcal/mol; more negative means stronger predicted binding. It ranks molecules, "
              "but it is not a measured affinity, and docking scores are typically only reliable to about a kcal/mol or more, so small differences do not "
              "separate molecules.</li>"
              "<li>Ligand efficiency is the score per heavy atom: a small molecule can be efficient with a modest score.</li>"
              "<li>PoseBusters checks that the best pose is physically possible (bond geometry, no clashes). A valid pose can still be the wrong pose, "
              "and an invalid one should not be trusted.</li>"
              "<li>Contacts are found by distance only, without angles, and the hydrophobic cutoff is generous, so the counts are high.</li></ul>")

    html_text = "\n".join([
        "<!doctype html>", "<html>", "<head>", '<meta charset="utf-8">', f"<title>{esc(REPORT_TITLE)}</title>", f"<style>{STYLE}</style>", "</head>", "<body>",
        f"<h1>{esc(REPORT_TITLE)}</h1>",
        '<nav><a href="#summary">Summary</a><a href="#setup">Setup</a><a href="#results">Results</a><a href="#how">How to read</a><a href="#files">Files</a></nav>',
        '<h2 id="summary">Summary</h2>', f'<div class="cards">{cards_html}</div>', "<h3>Notes</h3>", notes_html,
        '<h2 id="setup">Setup</h2>', table(["setting", "value"], settings), "<h3>Proteins</h3>",
        table(["protein", "UniProt", "structure", "resolution", "source", "chain used", "pockets docked"], protein_rows, raw={1, 2}),
        "<h3>Molecules</h3>", table(["molecule", "query", "source", "weight (Da)", "logP", "heavy atoms", "PubChem", "ChEMBL"], molecule_rows, raw={6, 7}),
        '<h2 id="results">Results</h2>', *sections,
        '<h2 id="how">How to read the results</h2>', how_to,
        '<h2 id="files">Files</h2>', files_html, "</body>", "</html>"])
    report_path.write_text(html_text, encoding="utf-8")
    note(messages, f"Wrote {report_path}")
    return {"report": report_path, "n_proteins": len(proteins), "n_molecules": len(ligands), "n_notes": len(notes), "n_images": n_images,
            "mb": report_path.stat().st_size / 1024 ** 2}


def finish(status: str, info: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Compile Output Report node complete.", f"Status: {status}"]
    if info:
        lines += [f"Proteins: {info['n_proteins']}", f"Molecules: {info['n_molecules']}", f"Notes flagged: {info['n_notes']}",
                  f"Figures embedded: {info['n_images']}", f"Report size (MB): {info['mb']:.2f}"]
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append(f"Outputs written: {REPORT_NAME}, compile_output_report_manifest.json, compile_output_report.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME,
                               "artifacts": [file_info(info["report"])] if info else []})
    if status != "PASS":
        raise SystemExit("Report compilation failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing {CONFIG_NAME}; run the Validate Parameters node first.")
        finish("FAIL", {}, warnings, errors, messages)
    out_dir = Path.cwd() / load_config(CONFIG_NAME)["paths"]["output_dir"]
    for name, node in (("protein_summary.json", "Prepare Receptors"), ("ligands.tsv", "Resolve Molecules"), ("docking_ranking.tsv", "Rank Docking Results"),
                       ("contact_fingerprint.tsv", "Extract Residue Contacts")):
        if not (out_dir / name).exists():
            errors.append(f"Missing {out_dir / name}; run the {node} node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    info: dict = {}
    try:
        info = run_report(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    finish("FAIL" if errors else "PASS", info, warnings, errors, messages)


if __name__ == "__main__":
    main()