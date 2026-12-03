#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path

node_version = "compute_similarity_matrix_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_similarity")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import RDLogger, rdBase
    from rdkit import DataStructs
    from rdkit.DataStructs.cDataStructs import ExplicitBitVect

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")

    rdkit_available = True
except Exception:
    DataStructs = None
    ExplicitBitVect = None
    rdkit_available = False


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    value = clean(x)
    return value == "" or value.lower() in {"nan", "none", "null", "na"}


def number_value(x, default=None):
    try:
        if is_blank(x):
            return default
        return float(clean(x))
    except Exception:
        return default


def int_value(x, default=0):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def read_tsv(path):
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: clean(row.get(key, "")) for key in fieldnames})


def write_json(path, obj):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2)


def html_escape(x):
    x = clean(x)
    return (
        x.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def table_html(rows, fieldnames=None, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"
    shown = rows[:max_rows]
    if fieldnames is None:
        fieldnames = list(shown[0].keys())
    header = "<tr>" + "".join(f"<th>{html_escape(c)}</th>" for c in fieldnames) + "</tr>"
    body = []
    for row in shown:
        body.append("<tr>" + "".join(f"<td>{html_escape(row.get(c, ''))}</td>" for c in fieldnames) + "</tr>")
    return "<table><thead>" + header + "</thead><tbody>" + "\n".join(body) + "</tbody></table>"


issues = []


def add_issue(severity, check_name, item="", message=""):
    issues.append({
        "severity": severity,
        "check_name": check_name,
        "item": item,
        "message": message,
    })


def bit_columns(rows):
    if not rows:
        return []
    return sorted(
        [col for col in rows[0].keys() if col.startswith("bit_")],
        key=lambda x: int_value(x.replace("bit_", ""), 0)
    )


def bitvect_from_row(row, bit_cols):
    fp = ExplicitBitVect(len(bit_cols))
    for i, col in enumerate(bit_cols):
        if clean(row.get(col)) == "1":
            fp.SetBit(i)
    return fp


def format_similarity(x):
    return f"{float(x):.6f}"


eligible_path = processed_dir / "constraint_filtered_compound_library.tsv"
fingerprint_matrix_path = processed_dir / "compound_fingerprint_matrix.tsv"
fingerprint_manifest_path = processed_dir / "compound_fingerprint_manifest.json"

if not eligible_path.exists():
    add_issue("ERROR", "eligible_library_available", str(eligible_path), "Run Apply Optional Selection Constraints before this node.")

if not fingerprint_matrix_path.exists():
    add_issue("ERROR", "fingerprint_matrix_available", str(fingerprint_matrix_path), "Run Calculate Fingerprints before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit DataStructs is required for Tanimoto similarity calculation.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Similarity calculation failed before reading inputs.")

eligible_rows = read_tsv(eligible_path)
fingerprint_rows = read_tsv(fingerprint_matrix_path)

if not eligible_rows:
    add_issue("ERROR", "eligible_library_nonempty", str(eligible_path), "Eligible compound library is empty.")

if not fingerprint_rows:
    add_issue("ERROR", "fingerprint_matrix_nonempty", str(fingerprint_matrix_path), "Fingerprint matrix is empty.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Similarity calculation failed because input tables are empty.")

required_cols = ["compound_id", "compound_name"]
missing_eligible_cols = [col for col in required_cols if col not in eligible_rows[0]]
missing_fingerprint_cols = ["compound_id"] if "compound_id" not in fingerprint_rows[0] else []

if missing_eligible_cols:
    add_issue("ERROR", "eligible_required_columns", str(eligible_path), "Missing columns: " + ", ".join(missing_eligible_cols))

if missing_fingerprint_cols:
    add_issue("ERROR", "fingerprint_required_columns", str(fingerprint_matrix_path), "Missing columns: " + ", ".join(missing_fingerprint_cols))

bit_cols = bit_columns(fingerprint_rows)
if not bit_cols:
    add_issue("ERROR", "fingerprint_bit_columns_available", str(fingerprint_matrix_path), "No bit_* columns found in fingerprint matrix.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Similarity calculation failed because required columns are missing.")

fingerprint_by_id = {clean(row.get("compound_id")): row for row in fingerprint_rows}

analysis_rows = []
missing_fingerprint = []

for row in eligible_rows:
    compound_id = clean(row.get("compound_id"))
    fp_row = fingerprint_by_id.get(compound_id)

    if fp_row is None:
        missing_fingerprint.append(compound_id)
        continue

    if clean(fp_row.get("fingerprint_status")) not in {"", "calculated"}:
        missing_fingerprint.append(compound_id)
        continue

    fp = bitvect_from_row(fp_row, bit_cols)
    analysis_rows.append({
        "compound_id": compound_id,
        "compound_name": clean(row.get("compound_name")),
        "fingerprint": fp,
        "eligible_row": row,
    })

for compound_id in missing_fingerprint:
    add_issue(
        "WARNING",
        "eligible_compound_has_fingerprint",
        compound_id,
        "Compound passed constraints but has no calculated fingerprint and was omitted from similarity matrix."
    )

if len(analysis_rows) < 2:
    add_issue("ERROR", "similarity_matrix_minimum_size", "constraint_filtered_compound_library.tsv", "At least two fingerprinted eligible compounds are required.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Similarity calculation failed after matching fingerprints.")

ids = [row["compound_id"] for row in analysis_rows]
names = [row["compound_name"] for row in analysis_rows]
fps = [row["fingerprint"] for row in analysis_rows]

similarity = []
for i, fp_i in enumerate(fps):
    row_values = []
    for j, fp_j in enumerate(fps):
        if i == j:
            row_values.append(1.0)
        else:
            row_values.append(float(DataStructs.TanimotoSimilarity(fp_i, fp_j)))
    similarity.append(row_values)

long_rows = []
for i in range(len(ids)):
    for j in range(i + 1, len(ids)):
        sim = similarity[i][j]
        long_rows.append({
            "compound_id_1": ids[i],
            "compound_name_1": names[i],
            "compound_id_2": ids[j],
            "compound_name_2": names[j],
            "tanimoto_similarity": format_similarity(sim),
            "tanimoto_distance": format_similarity(1.0 - sim),
        })

long_rows_sorted = sorted(long_rows, key=lambda row: (-number_value(row["tanimoto_similarity"], 0), row["compound_id_1"], row["compound_id_2"]))

matrix_fields = ["compound_id", "compound_name"] + ids
similarity_matrix_rows = []
distance_matrix_rows = []

for i, compound_id in enumerate(ids):
    sim_row = {
        "compound_id": compound_id,
        "compound_name": names[i],
    }
    dist_row = {
        "compound_id": compound_id,
        "compound_name": names[i],
    }

    for j, other_id in enumerate(ids):
        sim = similarity[i][j]
        sim_row[other_id] = format_similarity(sim)
        dist_row[other_id] = format_similarity(1.0 - sim)

    similarity_matrix_rows.append(sim_row)
    distance_matrix_rows.append(dist_row)

nearest_rows = []
for i, compound_id in enumerate(ids):
    neighbors = []
    for j, other_id in enumerate(ids):
        if i == j:
            continue
        neighbors.append((similarity[i][j], other_id, names[j]))

    neighbors = sorted(neighbors, key=lambda x: (-x[0], x[1]))
    nearest = neighbors[0]
    top5 = neighbors[:5]

    nearest_rows.append({
        "compound_id": compound_id,
        "compound_name": names[i],
        "nearest_neighbor_compound_id": nearest[1],
        "nearest_neighbor_compound_name": nearest[2],
        "nearest_neighbor_similarity": format_similarity(nearest[0]),
        "nearest_neighbor_distance": format_similarity(1.0 - nearest[0]),
        "mean_similarity_to_others": format_similarity(sum(x[0] for x in neighbors) / len(neighbors)),
        "max_similarity_to_others": format_similarity(max(x[0] for x in neighbors)),
        "min_similarity_to_others": format_similarity(min(x[0] for x in neighbors)),
        "top5_neighbor_compound_ids": ";".join(x[1] for x in top5),
        "top5_neighbor_similarities": ";".join(format_similarity(x[0]) for x in top5),
    })

pair_fields = [
    "compound_id_1",
    "compound_name_1",
    "compound_id_2",
    "compound_name_2",
    "tanimoto_similarity",
    "tanimoto_distance",
]

nearest_fields = [
    "compound_id",
    "compound_name",
    "nearest_neighbor_compound_id",
    "nearest_neighbor_compound_name",
    "nearest_neighbor_similarity",
    "nearest_neighbor_distance",
    "mean_similarity_to_others",
    "max_similarity_to_others",
    "min_similarity_to_others",
    "top5_neighbor_compound_ids",
    "top5_neighbor_similarities",
]

write_tsv(processed_dir / "compound_pairwise_similarity.tsv", long_rows_sorted, pair_fields)
write_tsv(processed_dir / "compound_similarity_matrix.tsv", similarity_matrix_rows, matrix_fields)
write_tsv(processed_dir / "compound_distance_matrix.tsv", distance_matrix_rows, matrix_fields)
write_tsv(processed_dir / "compound_nearest_neighbor_summary.tsv", nearest_rows, nearest_fields)

write_tsv(cached_dir / "compound_pairwise_similarity.tsv", long_rows_sorted, pair_fields)
write_tsv(cached_dir / "compound_similarity_matrix.tsv", similarity_matrix_rows, matrix_fields)
write_tsv(cached_dir / "compound_distance_matrix.tsv", distance_matrix_rows, matrix_fields)
write_tsv(cached_dir / "compound_nearest_neighbor_summary.tsv", nearest_rows, nearest_fields)

similarities = [number_value(row["tanimoto_similarity"], 0) for row in long_rows]
nearest_sims = [number_value(row["nearest_neighbor_similarity"], 0) for row in nearest_rows]

def mean(values):
    return sum(values) / len(values) if values else 0.0

def quantile(values, q):
    if not values:
        return 0.0
    values = sorted(values)
    if len(values) == 1:
        return values[0]
    pos = (len(values) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(values) - 1)
    frac = pos - lo
    return values[lo] + (values[hi] - values[lo]) * frac

manifest = {}
if fingerprint_manifest_path.exists():
    try:
        with fingerprint_manifest_path.open("r", encoding="utf-8") as handle:
            manifest = json.load(handle)
    except Exception:
        manifest = {}

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "similarity_metric": "tanimoto",
    "input_eligible_compounds": len(eligible_rows),
    "fingerprinted_compounds_in_matrix": len(analysis_rows),
    "omitted_eligible_compounds": len(missing_fingerprint),
    "pairwise_comparisons": len(long_rows),
    "fingerprint_method": manifest.get("fingerprint_method", ""),
    "fingerprint_radius": manifest.get("fingerprint_radius", ""),
    "fingerprint_n_bits": manifest.get("fingerprint_n_bits", len(bit_cols)),
    "mean_pairwise_similarity": round(mean(similarities), 6),
    "median_pairwise_similarity": round(quantile(similarities, 0.5), 6),
    "q90_pairwise_similarity": round(quantile(similarities, 0.9), 6),
    "mean_nearest_neighbor_similarity": round(mean(nearest_sims), 6),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "compound_similarity_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_similarity_summary.json", summary)
write_tsv(processed_dir / "compound_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound similarity matrix</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound similarity matrix</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Most similar compound pairs</h2>
{table_html(long_rows_sorted, pair_fields, max_rows=40)}
<h2>Nearest-neighbor summary</h2>
{table_html(nearest_rows, nearest_fields, max_rows=80)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_similarity_report.html").write_text(html, encoding="utf-8")

print("Compound similarity calculation complete.")
print("Status:", status)
print("Eligible compounds:", len(eligible_rows))
print("Fingerprinted compounds in matrix:", len(analysis_rows))
print("Pairwise comparisons:", len(long_rows))
print("Mean pairwise Tanimoto similarity:", f"{summary['mean_pairwise_similarity']:.6f}")
print("Mean nearest-neighbor similarity:", f"{summary['mean_nearest_neighbor_similarity']:.6f}")
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_similarity/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Compound similarity calculation failed. See data/processed/compound_similarity_issues.csv")