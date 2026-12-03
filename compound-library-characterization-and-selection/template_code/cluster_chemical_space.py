#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "cluster_chemical_space_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_clusters")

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
    if x is None:
        return ""
    try:
        if math.isnan(float(x)) or math.isinf(float(x)):
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def load_distance_matrix(rows):
    if not rows:
        return [], {}

    ids = []
    names = {}
    distance = {}

    matrix_cols = [
        col for col in rows[0].keys()
        if col not in {"compound_id", "compound_name"}
    ]

    for row in rows:
        compound_id = clean(row.get("compound_id"))
        if is_blank(compound_id):
            continue
        ids.append(compound_id)
        names[compound_id] = clean(row.get("compound_name"))
        distance.setdefault(compound_id, {})
        for other_id in matrix_cols:
            value = number_value(row.get(other_id), None)
            if value is not None:
                distance[compound_id][other_id] = value

    return ids, names, distance


def get_distance(distance, a, b):
    if a == b:
        return 0.0
    if a in distance and b in distance[a]:
        return distance[a][b]
    if b in distance and a in distance[b]:
        return distance[b][a]
    return 1.0


def average_linkage_distance(distance, members_a, members_b):
    values = []
    for a in members_a:
        for b in members_b:
            values.append(get_distance(distance, a, b))
    return sum(values) / len(values) if values else 1.0


def complete_linkage_distance(distance, members_a, members_b):
    values = []
    for a in members_a:
        for b in members_b:
            values.append(get_distance(distance, a, b))
    return max(values) if values else 1.0


def single_linkage_distance(distance, members_a, members_b):
    values = []
    for a in members_a:
        for b in members_b:
            values.append(get_distance(distance, a, b))
    return min(values) if values else 1.0


def cluster_distance(distance, members_a, members_b, method):
    method = clean(method).lower()
    if method == "complete":
        return complete_linkage_distance(distance, members_a, members_b)
    if method == "single":
        return single_linkage_distance(distance, members_a, members_b)
    return average_linkage_distance(distance, members_a, members_b)


def deterministic_agglomerative(ids, distance, target_cluster_count, method):
    clusters = {
        f"C{i + 1:04d}": [compound_id]
        for i, compound_id in enumerate(ids)
    }

    merges = []
    merge_step = 0

    while len(clusters) > target_cluster_count:
        cluster_items = sorted(clusters.items(), key=lambda item: item[0])
        best = None

        for i in range(len(cluster_items)):
            id_a, members_a = cluster_items[i]
            for j in range(i + 1, len(cluster_items)):
                id_b, members_b = cluster_items[j]
                dist = cluster_distance(distance, members_a, members_b, method)
                tie_key = (
                    round(dist, 12),
                    min(members_a),
                    min(members_b),
                    id_a,
                    id_b,
                )

                if best is None or tie_key < best["tie_key"]:
                    best = {
                        "cluster_a": id_a,
                        "cluster_b": id_b,
                        "members_a": members_a,
                        "members_b": members_b,
                        "distance": dist,
                        "tie_key": tie_key,
                    }

        merge_step += 1
        new_members = sorted(best["members_a"] + best["members_b"])
        new_id = f"M{merge_step:04d}"

        del clusters[best["cluster_a"]]
        del clusters[best["cluster_b"]]
        clusters[new_id] = new_members

        merges.append({
            "merge_step": str(merge_step),
            "new_cluster_id": new_id,
            "cluster_a": best["cluster_a"],
            "cluster_b": best["cluster_b"],
            "size_a": str(len(best["members_a"])),
            "size_b": str(len(best["members_b"])),
            "new_size": str(len(new_members)),
            "linkage_distance": format_number(best["distance"]),
            "linkage_similarity": format_number(1.0 - best["distance"]),
            "members": ";".join(new_members),
        })

    final_clusters = sorted(
        clusters.values(),
        key=lambda members: (min(members), len(members), ";".join(members))
    )

    return final_clusters, merges


def cluster_stats(distance, members):
    pair_distances = []
    for i in range(len(members)):
        for j in range(i + 1, len(members)):
            pair_distances.append(get_distance(distance, members[i], members[j]))

    if not pair_distances:
        return {
            "mean_within_cluster_distance": "0.000000",
            "max_within_cluster_distance": "0.000000",
            "mean_within_cluster_similarity": "1.000000",
            "max_within_cluster_similarity": "1.000000",
            "min_within_cluster_similarity": "1.000000",
        }

    mean_dist = sum(pair_distances) / len(pair_distances)
    max_dist = max(pair_distances)
    similarities = [1.0 - x for x in pair_distances]

    return {
        "mean_within_cluster_distance": format_number(mean_dist),
        "max_within_cluster_distance": format_number(max_dist),
        "mean_within_cluster_similarity": format_number(sum(similarities) / len(similarities)),
        "max_within_cluster_similarity": format_number(max(similarities)),
        "min_within_cluster_similarity": format_number(min(similarities)),
    }


def medoid_for_cluster(distance, members):
    best = None
    for compound_id in sorted(members):
        total_distance = sum(get_distance(distance, compound_id, other) for other in members)
        mean_distance = total_distance / len(members) if members else 0.0
        key = (round(mean_distance, 12), compound_id)
        if best is None or key < best["key"]:
            best = {
                "compound_id": compound_id,
                "mean_distance": mean_distance,
                "key": key,
            }
    return best["compound_id"], best["mean_distance"]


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
cluster_method = get_setting(config, params, "CLUSTERING_METHOD", "agglomerative_average")
cluster_linkage = get_setting(config, params, "CLUSTER_LINKAGE", "average")
cluster_count_setting = int_value(get_setting(config, params, "CLUSTER_COUNT", ""), 0)

eligible_path = processed_dir / "constraint_filtered_compound_library.tsv"
distance_matrix_path = processed_dir / "compound_distance_matrix.tsv"
nearest_neighbor_path = processed_dir / "compound_nearest_neighbor_summary.tsv"

if not eligible_path.exists():
    add_issue("ERROR", "eligible_library_available", str(eligible_path), "Run Apply Optional Selection Constraints before this node.")

if not distance_matrix_path.exists():
    add_issue("ERROR", "distance_matrix_available", str(distance_matrix_path), "Run Compute Similarity Matrix before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_cluster_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Chemical-space clustering failed before reading inputs.")

eligible_rows = read_tsv(eligible_path)
distance_rows = read_tsv(distance_matrix_path)
nearest_rows = read_tsv(nearest_neighbor_path) if nearest_neighbor_path.exists() else []

matrix_ids, matrix_names, distance = load_distance_matrix(distance_rows)
eligible_ids = [clean(row.get("compound_id")) for row in eligible_rows if not is_blank(row.get("compound_id"))]
analysis_ids = [compound_id for compound_id in eligible_ids if compound_id in matrix_ids]

if len(analysis_ids) < 2:
    add_issue("ERROR", "clustering_minimum_compounds", "compound_distance_matrix.tsv", "At least two compounds are required for clustering.")

missing_from_matrix = sorted(set(eligible_ids) - set(analysis_ids))
for compound_id in missing_from_matrix:
    add_issue("WARNING", "eligible_compound_in_distance_matrix", compound_id, "Eligible compound was not present in distance matrix and was omitted from clustering.")

if desired_subset_size <= 0:
    add_issue("ERROR", "desired_subset_size_valid", "DESIRED_SUBSET_SIZE", "Desired subset size must be greater than zero.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_cluster_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Chemical-space clustering failed after validating inputs.")

if cluster_count_setting > 0:
    target_cluster_count = min(cluster_count_setting, len(analysis_ids))
else:
    target_cluster_count = min(desired_subset_size, len(analysis_ids))

if target_cluster_count < 1:
    target_cluster_count = 1

method_lower = clean(cluster_method).lower()
if method_lower not in {"agglomerative", "agglomerative_average", "hierarchical", "hierarchical_average"}:
    add_issue(
        "WARNING",
        "clustering_method_supported",
        "CLUSTERING_METHOD",
        "Unsupported clustering method requested; using deterministic agglomerative clustering."
    )

if clean(cluster_linkage).lower() not in {"average", "complete", "single"}:
    add_issue(
        "WARNING",
        "cluster_linkage_supported",
        "CLUSTER_LINKAGE",
        "Unsupported linkage requested; using average linkage."
    )
    cluster_linkage = "average"

final_clusters, merge_rows = deterministic_agglomerative(
    sorted(analysis_ids),
    distance,
    target_cluster_count,
    cluster_linkage,
)

eligible_by_id = {clean(row.get("compound_id")): row for row in eligible_rows}
nearest_by_id = {clean(row.get("compound_id")): row for row in nearest_rows}

assignment_rows = []
cluster_summary_rows = []

for cluster_index, members in enumerate(final_clusters, start=1):
    cluster_id = f"CL{cluster_index:03d}"
    medoid_id, medoid_mean_distance = medoid_for_cluster(distance, members)
    stats = cluster_stats(distance, members)

    cluster_summary_rows.append({
        "cluster_id": cluster_id,
        "cluster_size": str(len(members)),
        "cluster_medoid_compound_id": medoid_id,
        "cluster_medoid_compound_name": matrix_names.get(medoid_id, ""),
        "cluster_medoid_mean_distance": format_number(medoid_mean_distance),
        "member_compound_ids": ";".join(members),
        "member_compound_names": ";".join(matrix_names.get(compound_id, "") for compound_id in members),
        **stats,
    })

    for compound_id in members:
        source_row = eligible_by_id.get(compound_id, {})
        nearest_row = nearest_by_id.get(compound_id, {})
        distance_to_medoid = get_distance(distance, compound_id, medoid_id)

        assignment = dict(source_row)
        assignment.update({
            "cluster_id": cluster_id,
            "cluster_size": str(len(members)),
            "cluster_medoid_compound_id": medoid_id,
            "cluster_medoid_compound_name": matrix_names.get(medoid_id, ""),
            "is_cluster_medoid": str(compound_id == medoid_id).upper(),
            "distance_to_cluster_medoid": format_number(distance_to_medoid),
            "similarity_to_cluster_medoid": format_number(1.0 - distance_to_medoid),
            "nearest_neighbor_compound_id": clean(nearest_row.get("nearest_neighbor_compound_id")),
            "nearest_neighbor_similarity": clean(nearest_row.get("nearest_neighbor_similarity")),
            "mean_similarity_to_others": clean(nearest_row.get("mean_similarity_to_others")),
        })
        assignment_rows.append(assignment)

assignment_rows = sorted(
    assignment_rows,
    key=lambda row: (
        clean(row.get("cluster_id")),
        0 if row.get("is_cluster_medoid") == "TRUE" else 1,
        clean(row.get("compound_id"))
    )
)

assignment_fieldnames = list(dict.fromkeys(
    list(eligible_rows[0].keys()) +
    [
        "cluster_id",
        "cluster_size",
        "cluster_medoid_compound_id",
        "cluster_medoid_compound_name",
        "is_cluster_medoid",
        "distance_to_cluster_medoid",
        "similarity_to_cluster_medoid",
        "nearest_neighbor_compound_id",
        "nearest_neighbor_similarity",
        "mean_similarity_to_others",
    ]
))

cluster_summary_fields = [
    "cluster_id",
    "cluster_size",
    "cluster_medoid_compound_id",
    "cluster_medoid_compound_name",
    "cluster_medoid_mean_distance",
    "member_compound_ids",
    "member_compound_names",
    "mean_within_cluster_distance",
    "max_within_cluster_distance",
    "mean_within_cluster_similarity",
    "max_within_cluster_similarity",
    "min_within_cluster_similarity",
]

merge_fields = [
    "merge_step",
    "new_cluster_id",
    "cluster_a",
    "cluster_b",
    "size_a",
    "size_b",
    "new_size",
    "linkage_distance",
    "linkage_similarity",
    "members",
]

write_tsv(processed_dir / "compound_cluster_assignments.tsv", assignment_rows, assignment_fieldnames)
write_tsv(processed_dir / "compound_cluster_summary.tsv", cluster_summary_rows, cluster_summary_fields)
write_tsv(processed_dir / "compound_cluster_merge_history.tsv", merge_rows, merge_fields)

write_tsv(cached_dir / "compound_cluster_assignments.tsv", assignment_rows, assignment_fieldnames)
write_tsv(cached_dir / "compound_cluster_summary.tsv", cluster_summary_rows, cluster_summary_fields)
write_tsv(cached_dir / "compound_cluster_merge_history.tsv", merge_rows, merge_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "clustering_method": "deterministic_agglomerative",
    "cluster_linkage": cluster_linkage,
    "desired_subset_size": desired_subset_size,
    "target_cluster_count": target_cluster_count,
    "eligible_compounds": len(eligible_rows),
    "clustered_compounds": len(assignment_rows),
    "clusters": len(cluster_summary_rows),
    "largest_cluster_size": max(int(row["cluster_size"]) for row in cluster_summary_rows) if cluster_summary_rows else 0,
    "singleton_clusters": sum(1 for row in cluster_summary_rows if int(row["cluster_size"]) == 1),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "compound_cluster_run_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_cluster_run_summary.json", summary)
write_tsv(processed_dir / "compound_cluster_issues.csv", issues, ["severity", "check_name", "item", "message"])

preview_fields = [
    "compound_id",
    "compound_name",
    "cluster_id",
    "cluster_size",
    "is_cluster_medoid",
    "similarity_to_cluster_medoid",
    "nearest_neighbor_similarity",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Chemical-space clustering</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Chemical-space clustering</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Cluster summary</h2>
{table_html(cluster_summary_rows, cluster_summary_fields)}
<h2>Cluster assignments preview</h2>
{table_html(assignment_rows, preview_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_cluster_report.html").write_text(html, encoding="utf-8")

print("Chemical-space clustering complete.")
print("Status:", status)
print("Eligible compounds:", len(eligible_rows))
print("Clustered compounds:", len(assignment_rows))
print("Clusters:", len(cluster_summary_rows))
print("Largest cluster size:", summary["largest_cluster_size"])
print("Singleton clusters:", summary["singleton_clusters"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_clusters/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Chemical-space clustering failed. See data/processed/compound_cluster_issues.csv")