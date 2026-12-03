#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
FIGURE_FORMATS = ("png", "svg")    # png to look at, svg to edit
SAVE_DPI = 200
COLOR_VALID = "#2a6f97"            # best pose passed the PoseBusters check
COLOR_INVALID = "#ced4da"          # best pose failed it
COLOR_UNCHECKED = "#6c757d"        # not checked
MAX_RESIDUES_IN_HEATMAP = 40       # residues with the most contacts are kept when there are more

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "generate_docking_plots.log"
MANIFEST_NAME = "generate_docking_plots_manifest.json"
PLOT_PREFIXES = ("affinity_ranking", "pocket_scores", "efficiency_vs_score", "contacts")

plt.rcParams.update({"figure.dpi": 120, "savefig.dpi": SAVE_DPI, "axes.spines.top": False, "axes.spines.right": False, "font.size": 11})


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def file_info(path: Path) -> dict:
    return {"file": str(path).replace("\\", "/"), "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else 0}


def load_config(path: str) -> dict[str, Any]:
    return yaml.safe_load((Path.cwd() / path).read_text(encoding="utf-8")) or {}


def read_table(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def num(value: Any) -> float | None:
    try:
        x = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return x if x == x else None


def pb_state(value: Any) -> str:
    text = str(value).strip().lower()
    return "valid" if text == "true" else "invalid" if text == "false" else "unchecked"


PB_COLOR = {"valid": COLOR_VALID, "invalid": COLOR_INVALID, "unchecked": COLOR_UNCHECKED}
PB_LABEL = {"valid": "PoseBusters valid", "invalid": "PoseBusters invalid", "unchecked": "not checked"}


def legend_for(states: list[str]):
    return [Patch(facecolor=PB_COLOR[s], edgecolor="#495057", hatch="//" if s == "invalid" else None, label=PB_LABEL[s])
            for s in ("valid", "invalid", "unchecked") if s in states]


def save(fig, figures_dir: Path, name: str, outputs: list[Path]) -> None:
    for ext in FIGURE_FORMATS:
        path = figures_dir / f"{name}.{ext}"
        fig.savefig(path, bbox_inches="tight")
        outputs.append(path)
    plt.close(fig)


def plot_ranking(protein: str, rows: list[dict], figures_dir: Path, outputs: list[Path]) -> None:
    rows = [r for r in rows if num(r["vina"]) is not None]
    names = [r["molecule_name"] for r in rows]
    scores = [num(r["vina"]) for r in rows]
    states = [pb_state(r.get("pb_valid")) for r in rows]
    fig, ax = plt.subplots(figsize=(7.6, max(2.6, 0.5 * len(rows) + 1.4)))
    y = np.arange(len(rows))
    bars = ax.barh(y, scores, color=[PB_COLOR[s] for s in states], edgecolor="#495057", linewidth=0.6)
    for bar, s in zip(bars, states):
        if s == "invalid":
            bar.set_hatch("//")
    for yi, score in zip(y, scores):
        ax.text(score, yi, f" {score:.1f} ", va="center", ha="right", fontsize=9.5)
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel("Vina score (kcal/mol); more negative means stronger predicted binding")
    ax.set_title(f"{protein}: predicted affinity of each molecule", loc="left")
    ax.set_xlim(min(scores) * 1.18, 0)
    fig.tight_layout(rect=(0, 0.09, 1, 1))                      # room at the bottom for the legend
    fig.legend(handles=legend_for(states), loc="lower center", ncol=3, frameon=False, fontsize=9)
    save(fig, figures_dir, f"affinity_ranking_{protein}", outputs)


def plot_pockets(protein: str, order: list[str], pocket_rows: list[dict], figures_dir: Path, outputs: list[Path]) -> bool:
    cells: dict[tuple[str, int], float] = {}
    for r in pocket_rows:
        value, pocket = num(r["best_vina"]), num(r["pocket"])
        if value is not None and pocket is not None:
            cells[(r["molecule_name"], int(pocket))] = value
    pockets = sorted({k for _, k in cells})
    if not pockets:
        return False
    data = np.full((len(order), len(pockets)), np.nan)
    for i, name in enumerate(order):
        for j, pocket in enumerate(pockets):
            data[i, j] = cells.get((name, pocket), np.nan)
    fig, ax = plt.subplots(figsize=(max(4.6, 1.1 * len(pockets) + 3.2), max(2.6, 0.5 * len(order) + 1.4)))
    image = ax.imshow(data, cmap="Blues_r", aspect="auto")
    ax.set_xticks(range(len(pockets)))
    ax.set_xticklabels([f"pocket {p}" for p in pockets])
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    lo, hi = np.nanmin(data), np.nanmax(data)
    for i in range(len(order)):
        for j in range(len(pockets)):
            if not np.isnan(data[i, j]):
                dark = (data[i, j] - lo) / (hi - lo + 1e-9) < 0.5
                ax.text(j, i, f"{data[i, j]:.1f}", ha="center", va="center", fontsize=9.5, color="white" if dark else "#212529")
    ax.set_title(f"{protein}: best Vina score of each molecule in each pocket", loc="left")
    fig.colorbar(image, ax=ax, label="Vina score (kcal/mol)", shrink=0.85)
    ax.spines[:].set_visible(False)
    save(fig, figures_dir, f"pocket_scores_{protein}", outputs)
    return True


def plot_efficiency(protein: str, rows: list[dict], figures_dir: Path, outputs: list[Path]) -> bool:
    rows = [r for r in rows if num(r["vina"]) is not None and num(r.get("ligand_efficiency")) is not None]
    if not rows:
        return False
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    states = [pb_state(r.get("pb_valid")) for r in rows]
    x = [num(r["vina"]) for r in rows]
    y = [num(r["ligand_efficiency"]) for r in rows]
    ax.scatter(x, y, s=70, c=[PB_COLOR[s] for s in states], edgecolors="#212529", linewidths=0.7, zorder=3)
    for r, xi, yi in zip(rows, x, y):
        ax.annotate(r["molecule_name"], (xi, yi), textcoords="offset points", xytext=(6, 5), fontsize=9)
    ax.set_xlabel("Vina score (kcal/mol)")
    ax.set_ylabel("ligand efficiency (kcal/mol per heavy atom)")
    ax.set_title(f"{protein}: score against efficiency", loc="left")
    ax.text(0.02, 0.97, "stronger and more efficient: upper left", transform=ax.transAxes, va="top", fontsize=8.5, color="#6c757d")
    ax.grid(alpha=0.25, zorder=0)
    ax.legend(handles=legend_for(states), loc="lower right", frameon=False, fontsize=9)
    save(fig, figures_dir, f"efficiency_vs_score_{protein}", outputs)
    return True


def plot_contacts(protein: str, order: list[str], contact_rows: list[dict], figures_dir: Path, outputs: list[Path]) -> bool:
    rows = [r for r in contact_rows if r["protein"] == protein]
    if not rows:
        return False
    per: dict[tuple[str, str], int] = {}
    for r in rows:
        key = (r["residue"], r["molecule_name"])
        per[key] = max(per.get(key, 0), 2 if r["type"] == "hbond" else 1)
    residues = {r["residue"]: int(re.sub(r"\D", "", r["resi"]) or 0) for r in rows}
    counts = {res: sum(1 for (rr, _) in per if rr == res) for res in residues}
    keep = sorted(sorted(residues, key=lambda res: (-counts[res], residues[res]))[:MAX_RESIDUES_IN_HEATMAP], key=lambda res: residues[res])
    molecules = [m for m in order if any(mm == m for (_, mm) in per)]
    data = np.array([[per.get((res, m), 0) for m in molecules] for res in keep])
    fig, ax = plt.subplots(figsize=(max(4.2, 0.85 * len(molecules) + 2.4), max(3.0, 0.3 * len(keep) + 1.4)))
    ax.imshow(data, cmap=ListedColormap(["#f1f3f5", "#9ecae1", "#08519c"]), vmin=0, vmax=2, aspect="auto")
    ax.set_xticks(range(len(molecules)))
    ax.set_xticklabels(molecules, rotation=45, ha="right")
    ax.set_yticks(range(len(keep)))
    ax.set_yticklabels(keep, fontsize=9)
    ax.set_xticks(np.arange(-0.5, len(molecules)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(keep)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="minor", length=0)
    ax.spines[:].set_visible(False)
    ax.set_title(f"{protein}: residues in contact with each molecule", loc="left")
    ax.legend(handles=[Patch(facecolor="#08519c", label="hydrogen bond"), Patch(facecolor="#9ecae1", label="hydrophobic contact only")],
              loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=9)
    save(fig, figures_dir, f"contacts_{protein}", outputs)
    return True


def run_plots(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    out_dir = Path.cwd() / cfg["paths"]["output_dir"]
    figures_dir = Path.cwd() / cfg["paths"]["figures_dir"]
    figures_dir.mkdir(parents=True, exist_ok=True)
    for prefix in PLOT_PREFIXES:                      # this node's own figures of an earlier run
        for old in figures_dir.glob(f"{prefix}_*"):
            old.unlink()

    ranking = read_table(out_dir / "docking_ranking.tsv")
    pocket_rows = read_table(out_dir / "docking_pocket_scores.tsv")
    contact_rows = read_table(out_dir / "contacts.tsv")
    if not ranking:
        raise RuntimeError("docking_ranking.tsv has no rows")

    outputs: list[Path] = []
    proteins = list(dict.fromkeys(r["protein"] for r in ranking))
    for protein in proteins:
        rows = sorted((r for r in ranking if r["protein"] == protein), key=lambda r: int(float(r["rank"])))
        order = [r["molecule_name"] for r in rows]
        plot_ranking(protein, rows, figures_dir, outputs)
        if not plot_pockets(protein, order, [r for r in pocket_rows if r["protein"] == protein], figures_dir, outputs):
            warnings.append(f"{protein}: no per-pocket scores; the pocket figure was skipped.")
        if not plot_efficiency(protein, rows, figures_dir, outputs):
            warnings.append(f"{protein}: no ligand efficiency values; the efficiency figure was skipped.")
        if not plot_contacts(protein, order, contact_rows, figures_dir, outputs):
            warnings.append(f"{protein}: no contacts; the contact figure was skipped.")
        note(messages, f"{protein}: figures written")
    return {"outputs": outputs, "proteins": proteins}


def finish(status: str, info: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Generate Docking Plots node complete.", f"Status: {status}"]
    outputs = info.get("outputs") or []
    if outputs:
        names = sorted(p.stem for p in outputs if p.suffix == ".png")
        lines += [f"Proteins: {len(info['proteins'])}", f"Figures: {len([p for p in outputs if p.suffix == '.png'])} ({', '.join(FIGURE_FORMATS)})"]
        lines += [f"  {n}" for n in names]
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: the figures in the figures folder, generate_docking_plots_manifest.json, generate_docking_plots.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME,
                               "artifacts": [file_info(p) for p in outputs]})
    if status != "PASS":
        raise SystemExit("Plot generation failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing {CONFIG_NAME}; run the Validate Parameters node first.")
        finish("FAIL", {}, warnings, errors, messages)
    out_dir = Path.cwd() / load_config(CONFIG_NAME)["paths"]["output_dir"]
    for name, node in (("docking_ranking.tsv", "Rank Docking Results"), ("docking_pocket_scores.tsv", "Rank Docking Results"),
                       ("contacts.tsv", "Extract Residue Contacts")):
        if not (out_dir / name).exists():
            errors.append(f"Missing {out_dir / name}; run the {node} node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    info: dict = {}
    try:
        info = run_plots(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    finish("FAIL" if errors else "PASS", info, warnings, errors, messages)


if __name__ == "__main__":
    main()