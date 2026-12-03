#!/usr/bin/env python3
# language: python

import csv
import json
import math
import random
from pathlib import Path

node_version = "select_diverse_representatives_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_selection")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    value = clean(x)
    return value == "" or value.lower() in {"nan", "none", "null", "na"}


def int_value(x, default=0):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def number_value(x, default=None):
    try:
        if is_blank(x):
            return default
        return float(clean(x))
    except Exception:
        return default


def bool_value(x, default=False):
    if is_blank(x):
        return default
    return clean(x).lower() in {"true", "t", "yes", "y", "1"}


def path_value(x):
    if x is None:
        return ""
    if isinstance(x, dict):
        for key in ["value", "path", "input", "default"]:
            if key in x:
                return path_value(x[key])
        return ""
    if isinstance(x, list):
        return ",".join(path_value(v) for v in x)
    return clean(x).replace("\\", "/")


def read_input_value(config, key, default=""):
    value = path_value(config.get(key))
    return value if not is_blank(value) else default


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


def load_parameters(path):
    if not Path(path).exists():
        return {}
    rows = read_tsv(path)
    out = {}
    for row in rows:
        key = clean(row.get("parameter"))
        value = clean(row.get("value"))
        if key:
            out[key] = value
    return out


def get_setting(config, params, key, default=""):
    value = read_input_value(config, key, "")
    if not is_blank(value):
        return value
    if key in params and not is_blank(params[key]):
        return clean(params[key])
    return default


def format_number(x, digits=6):
    try:
        if x is None or math.isnan(float(x)) or math.isinf(float(x)):
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def load_distance_matrix(rows):
    if not rows:
        return {}
    matrix_cols = [col for col in rows[0].keys() if col not in {"compound_id", "compound_name"}]
    distance = {}
    for row in rows:
        compound_id = clean(row.get("compound_id"))
        if not compound_id:
            continue
        distance.setdefault(compound_id, {})
        for other_id in matrix_cols:
            value = number_value(row.get(other_id), None)
            if value is not None:
                distance[compound_id][other_id] = value
    return distance


def get_distance(distance, a, b):
    if a == b:
        return 0.0
    if a in distance and b in distance[a]:
        return distance[a][b]
    if b in distance and a in distance[b]:
        return distance[b][a]
    return 1.0


def candidate_inventory_rank(row):
    usable = 0 if clean(row.get("inventory_usable")).upper() == "TRUE" else 1
    amount = number_value(row.get("amount_mg"), -1.0)
    return usable, -amount


def candidate_medoid_rank(row):
    is_medoid = clean(row.get("is_cluster_medoid")).upper() == "TRUE"
    distance_to_medoid = number_value(row.get("distance_to_cluster_medoid"), 1.0)
    nearest_similarity = number_value(row.get("nearest_neighbor_similarity"), 1.0)
    inventory_rank = candidate_inventory_rank(row)
    return (
        0 if is_medoid else 1,
        inventory_rank[0],
        distance_to_medoid,
        nearest_similarity,
        inventory_rank[1],
        clean(row.get("compound_id")),
    )


def min_distance_to_selected(distance, candidate_id, selected_ids):
    if not selected_ids:
        return 1.0
    return min(get_distance(distance, candidate_id, selected_id) for selected_id in selected_ids)


def mean_distance_to_selected(distance, candidate_id, selected_ids):
    if not selected_ids:
        return 1.0
    values = [get_distance(distance, candidate_id, selected_id) for selected_id in selected_ids]
    return sum(values) / len(values)


def diversity_fill_rank(row, selected_ids, distance):
    compound_id = clean(row.get("compound_id"))
    min_dist = min_distance_to_selected(distance, compound_id, selected_ids)
    mean_dist = mean_distance_to_selected(distance, compound_id, selected_ids)
    cluster_size = int_value(row.get("cluster_size"), 1)
    medoid_distance = number_value(row.get("distance_to_cluster_medoid"), 0.0)
    inventory_rank = candidate_inventory_rank(row)

    return (
        -min_dist,
        -mean_dist,
        -cluster_size,
        -medoid_distance,
        inventory_rank[0],
        inventory_rank[1],
        compound_id,
    )


def add_selection(row, selected_rows, selected_ids, rank, phase, reason, distance):
    compound_id = clean(row.get("compound_id"))
    if compound_id in selected_ids:
        return False

    min_dist = min_distance_to_selected(distance, compound_id, selected_ids)
    mean_dist = mean_distance_to_selected(distance, compound_id, selected_ids)

    out = dict(row)
    out.update({
        "selection_rank": str(rank),
        "selection_status": "selected",
        "selection_phase": phase,
        "selection_reason": reason,
        "min_distance_to_previous_selected": "" if not selected_ids else format_number(min_dist),
        "mean_distance_to_previous_selected": "" if not selected_ids else format_number(mean_dist),
        "max_similarity_to_previous_selected": "" if not selected_ids else format_number(1.0 - min_dist),
    })

    selected_rows.append(out)
    selected_ids.append(compound_id)
    return True


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as handle:
    config = json.load(handle)

params = {}
selection_parameter_path = read_input_value(config, "SELECTION_PARAMETERS_FILE", "input/selection_parameters.tsv")
if Path(selection_parameter_path).exists():
    params.update(load_parameters(selection_parameter_path))

effective_parameter_path = processed_dir / "compound_library_effective_parameters.tsv"
if effective_parameter_path.exists():
    params.update(load_parameters(effective_parameter_path))

desired_subset_size = int_value(get_setting(config, params, "DESIRED_SUBSET_SIZE", "12"), 12)
tie_break_seed = int_value(get_setting(config, params, "TIE_BREAK_SEED", "1"), 1)

cluster_assignment_path = processed_dir / "compound_cluster_assignments.tsv"
cluster_summary_path = processed_dir / "compound_cluster_summary.tsv"
distance_matrix_path = processed_dir / "compound_distance_matrix.tsv"

if not cluster_assignment_path.exists():
    add_issue("ERROR", "cluster_assignments_available", str(cluster_assignment_path), "Run Cluster Chemical Space before this node.")

if not cluster_summary_path.exists():
    add_issue("ERROR", "cluster_summary_available", str(cluster_summary_path), "Run Cluster Chemical Space before this node.")

if not distance_matrix_path.exists():
    add_issue("ERROR", "distance_matrix_available", str(distance_matrix_path), "Run Compute Similarity Matrix before this node.")

if desired_subset_size <= 0:
    add_issue("ERROR", "desired_subset_size_valid", "DESIRED_SUBSET_SIZE", "Desired subset size must be greater than zero.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_diverse_selection_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Diverse representative selection failed before reading inputs.")

assignment_rows = read_tsv(cluster_assignment_path)
cluster_summary_rows = read_tsv(cluster_summary_path)
distance_rows = read_tsv(distance_matrix_path)
distance = load_distance_matrix(distance_rows)

if not assignment_rows:
    add_issue("ERROR", "cluster_assignments_nonempty", str(cluster_assignment_path), "Cluster assignment table is empty.")

if desired_subset_size > len(assignment_rows):
    add_issue(
        "WARNING",
        "desired_subset_size_available",
        "DESIRED_SUBSET_SIZE",
        f"Requested {desired_subset_size} compounds but only {len(assignment_rows)} clustered candidates are available. Selecting all available compounds."
    )
    desired_subset_size = len(assignment_rows)

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_diverse_selection_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Diverse representative selection failed after reading inputs.")

random.seed(tie_break_seed)

clusters = {}
for row in assignment_rows:
    cluster_id = clean(row.get("cluster_id"))
    clusters.setdefault(cluster_id, []).append(row)

selected_rows = []
selected_ids = []
selection_rank = 1

cluster_order = sorted(
    clusters.keys(),
    key=lambda cid: (
        -len(clusters[cid]),
        cid
    )
)

for cluster_id in cluster_order:
    if len(selected_rows) >= desired_subset_size:
        break

    candidates = sorted(clusters[cluster_id], key=candidate_medoid_rank)
    chosen = candidates[0]
    reason = (
        "Primary cluster representative. Preferred cluster medoid, inventory usability, larger available amount, "
        "lower distance to medoid, and deterministic compound-id tie-break."
    )

    if add_selection(chosen, selected_rows, selected_ids, selection_rank, "one_per_cluster", reason, distance):
        selection_rank += 1

remaining_candidates = [
    row for row in assignment_rows
    if clean(row.get("compound_id")) not in set(selected_ids)
]

while len(selected_rows) < desired_subset_size and remaining_candidates:
    remaining_candidates = sorted(
        remaining_candidates,
        key=lambda row: diversity_fill_rank(row, selected_ids, distance)
    )
    chosen = remaining_candidates.pop(0)
    reason = (
        "Diversity fill. Selected by maximum minimum Tanimoto distance to already selected compounds, "
        "then mean distance, cluster size, inventory usability, amount available, and compound-id tie-break."
    )

    if add_selection(chosen, selected_rows, selected_ids, selection_rank, "max_min_diversity_fill", reason, distance):
        selection_rank += 1

selected_id_set = set(selected_ids)

nonselected_rows = []
for row in assignment_rows:
    compound_id = clean(row.get("compound_id"))
    if compound_id in selected_id_set:
        continue

    min_dist = min_distance_to_selected(distance, compound_id, selected_ids)
    mean_dist = mean_distance_to_selected(distance, compound_id, selected_ids)

    out = dict(row)
    out.update({
        "selection_status": "not_selected",
        "selection_phase": "",
        "selection_reason": "Not selected because requested subset size was filled by more representative or more diverse candidates.",
        "min_distance_to_selected_subset": format_number(min_dist),
        "mean_distance_to_selected_subset": format_number(mean_dist),
        "max_similarity_to_selected_subset": format_number(1.0 - min_dist),
    })
    nonselected_rows.append(out)

selection_trace_rows = []

for row in selected_rows:
    selection_trace_rows.append({
        "compound_id": clean(row.get("compound_id")),
        "compound_name": clean(row.get("compound_name")),
        "selection_rank": clean(row.get("selection_rank")),
        "selection_phase": clean(row.get("selection_phase")),
        "cluster_id": clean(row.get("cluster_id")),
        "cluster_size": clean(row.get("cluster_size")),
        "is_cluster_medoid": clean(row.get("is_cluster_medoid")),
        "min_distance_to_previous_selected": clean(row.get("min_distance_to_previous_selected")),
        "mean_distance_to_previous_selected": clean(row.get("mean_distance_to_previous_selected")),
        "max_similarity_to_previous_selected": clean(row.get("max_similarity_to_previous_selected")),
        "selection_reason": clean(row.get("selection_reason")),
    })

selected_by_cluster = {}
for row in selected_rows:
    cluster_id = clean(row.get("cluster_id"))
    selected_by_cluster[cluster_id] = selected_by_cluster.get(cluster_id, 0) + 1

cluster_selection_summary_rows = []
for row in cluster_summary_rows:
    cluster_id = clean(row.get("cluster_id"))
    cluster_selection_summary_rows.append({
        "cluster_id": cluster_id,
        "cluster_size": clean(row.get("cluster_size")),
        "cluster_medoid_compound_id": clean(row.get("cluster_medoid_compound_id")),
        "selected_compounds_from_cluster": str(selected_by_cluster.get(cluster_id, 0)),
        "selected_compound_ids": ";".join(
            clean(selected.get("compound_id"))
            for selected in selected_rows
            if clean(selected.get("cluster_id")) == cluster_id
        ),
        "selected_compound_names": ";".join(
            clean(selected.get("compound_name"))
            for selected in selected_rows
            if clean(selected.get("cluster_id")) == cluster_id
        ),
        "member_compound_ids": clean(row.get("member_compound_ids")),
    })

selection_extra_fields = [
    "selection_rank",
    "selection_status",
    "selection_phase",
    "selection_reason",
    "min_distance_to_previous_selected",
    "mean_distance_to_previous_selected",
    "max_similarity_to_previous_selected",
]

nonselected_extra_fields = [
    "selection_status",
    "selection_phase",
    "selection_reason",
    "min_distance_to_selected_subset",
    "mean_distance_to_selected_subset",
    "max_similarity_to_selected_subset",
]

selected_fieldnames = list(dict.fromkeys(list(assignment_rows[0].keys()) + selection_extra_fields))
nonselected_fieldnames = list(dict.fromkeys(list(assignment_rows[0].keys()) + nonselected_extra_fields))

trace_fields = [
    "compound_id",
    "compound_name",
    "selection_rank",
    "selection_phase",
    "cluster_id",
    "cluster_size",
    "is_cluster_medoid",
    "min_distance_to_previous_selected",
    "mean_distance_to_previous_selected",
    "max_similarity_to_previous_selected",
    "selection_reason",
]

cluster_selection_fields = [
    "cluster_id",
    "cluster_size",
    "cluster_medoid_compound_id",
    "selected_compounds_from_cluster",
    "selected_compound_ids",
    "selected_compound_names",
    "member_compound_ids",
]

write_tsv(processed_dir / "selected_diverse_compound_subset.tsv", selected_rows, selected_fieldnames)
write_tsv(processed_dir / "nonselected_diverse_compound_candidates.tsv", nonselected_rows, nonselected_fieldnames)
write_tsv(processed_dir / "compound_diverse_selection_trace.tsv", selection_trace_rows, trace_fields)
write_tsv(processed_dir / "compound_cluster_selection_summary.tsv", cluster_selection_summary_rows, cluster_selection_fields)

write_tsv(cached_dir / "selected_diverse_compound_subset.tsv", selected_rows, selected_fieldnames)
write_tsv(cached_dir / "compound_diverse_selection_trace.tsv", selection_trace_rows, trace_fields)

selected_pair_distances = []
for i in range(len(selected_ids)):
    for j in range(i + 1, len(selected_ids)):
        selected_pair_distances.append(get_distance(distance, selected_ids[i], selected_ids[j]))

selected_pair_similarities = [1.0 - value for value in selected_pair_distances]

def mean(values):
    return sum(values) / len(values) if values else 0.0

def minimum(values):
    return min(values) if values else 0.0

def maximum(values):
    return max(values) if values else 0.0

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "selection_method": "cluster_medoid_then_max_min_tanimoto_distance",
    "desired_subset_size": desired_subset_size,
    "tie_break_seed": tie_break_seed,
    "candidate_compounds": len(assignment_rows),
    "selected_compounds": len(selected_rows),
    "nonselected_candidates": len(nonselected_rows),
    "clusters_available": len(clusters),
    "clusters_represented": len(set(clean(row.get("cluster_id")) for row in selected_rows)),
    "selected_cluster_medoids": sum(1 for row in selected_rows if clean(row.get("is_cluster_medoid")).upper() == "TRUE"),
    "mean_selected_pairwise_distance": round(mean(selected_pair_distances), 6),
    "minimum_selected_pairwise_distance": round(minimum(selected_pair_distances), 6),
    "maximum_selected_pairwise_similarity": round(maximum(selected_pair_similarities), 6),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "compound_diverse_selection_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_diverse_selection_summary.json", summary)
write_tsv(processed_dir / "compound_diverse_selection_issues.csv", issues, ["severity", "check_name", "item", "message"])

preview_fields = [
    "selection_rank",
    "compound_id",
    "compound_name",
    "cluster_id",
    "cluster_size",
    "is_cluster_medoid",
    "molecular_weight",
    "clogp",
    "tpsa",
    "qed",
    "selection_phase",
]

preview_fields = [field for field in preview_fields if field in selected_fieldnames]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Diverse compound subset selection</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Diverse compound subset selection</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Selected subset</h2>
{table_html(selected_rows, preview_fields)}
<h2>Selection trace</h2>
{table_html(selection_trace_rows, trace_fields)}
<h2>Cluster selection summary</h2>
{table_html(cluster_selection_summary_rows, cluster_selection_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_diverse_selection_report.html").write_text(html, encoding="utf-8")

print("Diverse representative selection complete.")
print("Status:", status)
print("Candidate compounds:", len(assignment_rows))
print("Desired subset size:", desired_subset_size)
print("Selected compounds:", len(selected_rows))
print("Clusters available:", len(clusters))
print("Clusters represented:", summary["clusters_represented"])
print("Selected cluster medoids:", summary["selected_cluster_medoids"])
print("Maximum selected pairwise similarity:", f"{summary['maximum_selected_pairwise_similarity']:.6f}")
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_selection/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Diverse representative selection failed. See data/processed/compound_diverse_selection_issues.csv")