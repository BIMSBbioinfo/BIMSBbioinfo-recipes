#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "cluster_analog_chemical_space_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_clusters")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

issues = []


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    value = clean(x)
    return value == "" or value.lower() in {"nan", "none", "null", "na"}


def add_issue(severity, check_name, item="", message=""):
    issues.append({
        "severity": severity,
        "check_name": check_name,
        "item": item,
        "message": message,
    })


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


def write_csv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: clean(row.get(key, "")) for key in fieldnames})


def write_json(path, obj):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2)


def html_escape(x):
    x = clean(x)
    return x.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def table_html(rows, fieldnames, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"
    shown = rows[:max_rows]
    header = "<tr>" + "".join(f"<th>{html_escape(c)}</th>" for c in fieldnames) + "</tr>"
    body = []
    for row in shown:
        body.append("<tr>" + "".join(f"<td>{html_escape(row.get(c, ''))}</td>" for c in fieldnames) + "</tr>")
    return "<table><thead>" + header + "</thead><tbody>" + "\n".join(body) + "</tbody></table>"


def parse_float(x, default=None):
    try:
        if is_blank(x):
            return default
        return float(clean(x))
    except Exception:
        return default


def parse_int(x, default=None):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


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


def get_param(params, key, default=""):
    value = params.get(key, "")
    return clean(value) if not is_blank(value) else default


def bitstring_to_set(bitstring):
    bitstring = clean(bitstring)
    return {idx for idx, value in enumerate(bitstring) if value == "1"}


def tanimoto_sets(a, b):
    union = len(a.union(b))
    if union == 0:
        return 0.0
    return len(a.intersection(b)) / union


def row_rank(row):
    rank = parse_int(row.get("analog_rank"))
    return rank if rank is not None else 10**9


def candidate_id(row):
    return clean(row.get("analog_candidate_id"))


def mean(values):
    values = [v for v in values if v is not None and math.isfinite(v)]
    return sum(values) / len(values) if values else 0.0


ranked_path = processed_dir / "ranked_analogs.tsv"
fallback_path = processed_dir / "ranked_analog_candidates_all.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not ranked_path.exists() and fallback_path.exists():
    ranked_path = fallback_path

if not ranked_path.exists():
    add_issue("ERROR", "ranked_analogs_available", str(ranked_path), "Run Apply Similarity Thresholds and Rank Analogs before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_clustering_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog clustering failed before reading inputs.")

rows = read_tsv(ranked_path)
params = load_parameters(params_path)

ranked_rows = [
    dict(row)
    for row in rows
    if clean(row.get("analog_ranking_status")) == "ranked"
]

if not ranked_rows:
    ranked_rows = [
        dict(row)
        for row in rows
        if not is_blank(row.get("analog_rank")) and not is_blank(row.get("fingerprint_bitstring"))
    ]

if not ranked_rows:
    add_issue("ERROR", "ranked_rows_nonempty", str(ranked_path), "No ranked analog rows are available for clustering.")

default_cluster_threshold = max(parse_float(get_param(params, "LOCAL_RDKIT_SIMILARITY_THRESHOLD", "0.55"), 0.55), 0.65)
cluster_threshold = parse_float(
    get_param(params, "ANALOG_CLUSTER_SIMILARITY_THRESHOLD", ""),
    default_cluster_threshold,
)

if cluster_threshold is None or cluster_threshold <= 0 or cluster_threshold > 1:
    cluster_threshold = default_cluster_threshold
    add_issue("WARNING", "cluster_threshold_valid", "ANALOG_CLUSTER_SIMILARITY_THRESHOLD", "Invalid cluster threshold; used default.")

ranked_rows = sorted(ranked_rows, key=lambda row: (row_rank(row), candidate_id(row)))

bitsets = {}
valid_rows = []
invalid_rows = []

for row in ranked_rows:
    cid = candidate_id(row)
    bitstring = clean(row.get("fingerprint_bitstring"))
    if is_blank(cid) or is_blank(bitstring) or any(ch not in {"0", "1"} for ch in bitstring):
        add_issue("WARNING", "fingerprint_bitstring_valid", cid, "Missing or invalid fingerprint bitstring; analog excluded from clustering.")
        invalid_rows.append(row)
    else:
        bitsets[cid] = bitstring_to_set(bitstring)
        valid_rows.append(row)

if not valid_rows:
    add_issue("ERROR", "valid_clusterable_analogs", "fingerprint_bitstring", "No analogs have usable fingerprint bitstrings.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_clustering_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog clustering failed. See data/processed/analog_clustering_issues.csv")

similarity_lookup = {}
pairwise_rows = []

for i in range(len(valid_rows)):
    id_a = candidate_id(valid_rows[i])
    bits_a = bitsets[id_a]

    for j in range(i + 1, len(valid_rows)):
        id_b = candidate_id(valid_rows[j])
        bits_b = bitsets[id_b]
        similarity = tanimoto_sets(bits_a, bits_b)

        similarity_lookup[(id_a, id_b)] = similarity
        similarity_lookup[(id_b, id_a)] = similarity

        pairwise_rows.append({
            "analog_candidate_id_a": id_a,
            "analog_candidate_id_b": id_b,
            "analog_rank_a": clean(valid_rows[i].get("analog_rank")),
            "analog_rank_b": clean(valid_rows[j].get("analog_rank")),
            "analog_pref_name_a": clean(valid_rows[i].get("analog_pref_name")),
            "analog_pref_name_b": clean(valid_rows[j].get("analog_pref_name")),
            "analog_pairwise_tanimoto_similarity": number_string(similarity),
            "same_cluster": "",
        })

assigned = {}
clusters = []
cluster_number = 0

for seed in valid_rows:
    seed_id = candidate_id(seed)
    if seed_id in assigned:
        continue

    cluster_number += 1
    cluster_id = f"CLUSTER{cluster_number:03d}"

    member_ids = []
    for row in valid_rows:
        cid = candidate_id(row)
        if cid in assigned:
            continue

        similarity = 1.0 if cid == seed_id else similarity_lookup.get((seed_id, cid), 0.0)
        if cid == seed_id or similarity >= cluster_threshold:
            member_ids.append(cid)

    for cid in member_ids:
        assigned[cid] = cluster_id

    clusters.append({
        "cluster_id": cluster_id,
        "seed_id": seed_id,
        "member_ids": member_ids,
    })

row_by_id = {candidate_id(row): row for row in valid_rows}

cluster_summary_rows = []
clustered_rows = []

for cluster_index, cluster in enumerate(clusters, start=1):
    cluster_id = cluster["cluster_id"]
    member_ids = cluster["member_ids"]
    member_rows = [row_by_id[cid] for cid in member_ids]

    intra_values = []
    for i in range(len(member_ids)):
        for j in range(i + 1, len(member_ids)):
            intra_values.append(similarity_lookup.get((member_ids[i], member_ids[j]), 0.0))

    mean_intra = mean(intra_values)
    min_intra = min(intra_values) if intra_values else 1.0
    max_intra = max(intra_values) if intra_values else 1.0

    medoid_id = ""
    medoid_mean_similarity = -1.0

    for cid in member_ids:
        similarities = []
        for other_id in member_ids:
            if cid == other_id:
                similarities.append(1.0)
            else:
                similarities.append(similarity_lookup.get((cid, other_id), 0.0))
        candidate_mean = mean(similarities)

        if (
            candidate_mean > medoid_mean_similarity
            or (
                candidate_mean == medoid_mean_similarity
                and row_rank(row_by_id[cid]) < row_rank(row_by_id.get(medoid_id, {}))
            )
        ):
            medoid_id = cid
            medoid_mean_similarity = candidate_mean

    top_row = sorted(member_rows, key=lambda row: (row_rank(row), candidate_id(row)))[0]
    top_id = candidate_id(top_row)

    cluster_rank_scores = [
        parse_float(row.get("analog_composite_rank_score"))
        for row in member_rows
        if parse_float(row.get("analog_composite_rank_score")) is not None
    ]
    cluster_tanimoto_values = [
        parse_float(row.get("local_tanimoto_similarity"))
        for row in member_rows
        if parse_float(row.get("local_tanimoto_similarity")) is not None
    ]

    activity_count = sum(parse_int(row.get("chembl_activity_record_count"), 0) or 0 for row in member_rows)

    cluster_summary = {
        "cluster_id": cluster_id,
        "cluster_rank": cluster_index,
        "cluster_assignment_method": "rank_ordered_leader_by_fingerprint_tanimoto",
        "cluster_similarity_threshold": number_string(cluster_threshold),
        "cluster_size": len(member_ids),
        "cluster_member_ids": ";".join(member_ids),
        "cluster_top_ranked_candidate_id": top_id,
        "cluster_top_ranked_pref_name": clean(top_row.get("analog_pref_name")),
        "cluster_top_rank": clean(top_row.get("analog_rank")),
        "cluster_top_composite_rank_score": clean(top_row.get("analog_composite_rank_score")),
        "cluster_medoid_candidate_id": medoid_id,
        "cluster_medoid_pref_name": clean(row_by_id[medoid_id].get("analog_pref_name")) if medoid_id else "",
        "cluster_medoid_mean_similarity": number_string(medoid_mean_similarity),
        "cluster_mean_intra_similarity": number_string(mean_intra),
        "cluster_min_intra_similarity": number_string(min_intra),
        "cluster_max_intra_similarity": number_string(max_intra),
        "cluster_mean_query_similarity": number_string(mean(cluster_tanimoto_values)),
        "cluster_max_query_similarity": number_string(max(cluster_tanimoto_values) if cluster_tanimoto_values else None),
        "cluster_mean_composite_rank_score": number_string(mean(cluster_rank_scores)),
        "cluster_max_composite_rank_score": number_string(max(cluster_rank_scores) if cluster_rank_scores else None),
        "cluster_activity_record_count": activity_count,
        "cluster_members_with_activity": sum(1 for row in member_rows if (parse_int(row.get("chembl_activity_record_count"), 0) or 0) > 0),
        "cluster_members_with_chembl_id": sum(1 for row in member_rows if clean(row.get("has_chembl_id")).upper() == "TRUE"),
        "cluster_contains_possible_query_connectivity_match": str(any(clean(row.get("possible_query_connectivity_match")).upper() == "TRUE" for row in member_rows)).upper(),
    }
    cluster_summary_rows.append(cluster_summary)

    for row in member_rows:
        cid = candidate_id(row)
        similarity_to_medoid = 1.0 if cid == medoid_id else similarity_lookup.get((cid, medoid_id), 0.0)
        out = dict(row)
        out.update(cluster_summary)
        out.update({
            "cluster_member_role": "top_ranked;medoid" if cid == top_id and cid == medoid_id else ("top_ranked" if cid == top_id else ("medoid" if cid == medoid_id else "member")),
            "similarity_to_cluster_medoid": number_string(similarity_to_medoid),
        })
        clustered_rows.append(out)

for pair in pairwise_rows:
    cluster_a = assigned.get(pair["analog_candidate_id_a"], "")
    cluster_b = assigned.get(pair["analog_candidate_id_b"], "")
    pair["cluster_id_a"] = cluster_a
    pair["cluster_id_b"] = cluster_b
    pair["same_cluster"] = str(cluster_a != "" and cluster_a == cluster_b).upper()

for row in invalid_rows:
    out = dict(row)
    out.update({
        "cluster_id": "",
        "cluster_rank": "",
        "cluster_assignment_method": "not_clustered_invalid_fingerprint",
        "cluster_similarity_threshold": number_string(cluster_threshold),
        "cluster_size": "",
        "cluster_member_ids": "",
        "cluster_top_ranked_candidate_id": "",
        "cluster_top_ranked_pref_name": "",
        "cluster_top_rank": "",
        "cluster_top_composite_rank_score": "",
        "cluster_medoid_candidate_id": "",
        "cluster_medoid_pref_name": "",
        "cluster_medoid_mean_similarity": "",
        "cluster_mean_intra_similarity": "",
        "cluster_min_intra_similarity": "",
        "cluster_max_intra_similarity": "",
        "cluster_mean_query_similarity": "",
        "cluster_max_query_similarity": "",
        "cluster_mean_composite_rank_score": "",
        "cluster_max_composite_rank_score": "",
        "cluster_activity_record_count": "",
        "cluster_members_with_activity": "",
        "cluster_members_with_chembl_id": "",
        "cluster_contains_possible_query_connectivity_match": "",
        "cluster_member_role": "not_clustered",
        "similarity_to_cluster_medoid": "",
    })
    clustered_rows.append(out)

clustered_rows = sorted(
    clustered_rows,
    key=lambda row: (
        parse_int(row.get("cluster_rank"), 10**9),
        row_rank(row),
        candidate_id(row),
    ),
)

base_fields = list(rows[0].keys()) if rows else []
cluster_fields = list(cluster_summary_rows[0].keys()) if cluster_summary_rows else [
    "cluster_id",
    "cluster_rank",
    "cluster_assignment_method",
    "cluster_similarity_threshold",
]
extra_fields = cluster_fields + ["cluster_member_role", "similarity_to_cluster_medoid"]
clustered_fields = list(dict.fromkeys(base_fields + extra_fields))

pairwise_fields = [
    "analog_candidate_id_a",
    "analog_candidate_id_b",
    "analog_rank_a",
    "analog_rank_b",
    "analog_pref_name_a",
    "analog_pref_name_b",
    "analog_pairwise_tanimoto_similarity",
    "cluster_id_a",
    "cluster_id_b",
    "same_cluster",
]

write_tsv(processed_dir / "analog_clusters.tsv", clustered_rows, clustered_fields)
write_tsv(processed_dir / "analog_cluster_summary.tsv", cluster_summary_rows, cluster_fields)
write_tsv(processed_dir / "analog_pairwise_similarity.tsv", pairwise_rows, pairwise_fields)

write_tsv(cached_dir / "analog_clusters.tsv", clustered_rows, clustered_fields)
write_tsv(cached_dir / "analog_cluster_summary.tsv", cluster_summary_rows, cluster_fields)
write_tsv(cached_dir / "analog_pairwise_similarity.tsv", pairwise_rows, pairwise_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_clustering_issues.csv", issues, ["severity", "check_name", "item", "message"])

cluster_sizes = [parse_int(row.get("cluster_size"), 0) or 0 for row in cluster_summary_rows]
summary = {
    "status": status,
    "node_version": node_version,
    "ranked_analogs_input": len(ranked_rows),
    "clustered_analogs": len(valid_rows),
    "clusters": len(cluster_summary_rows),
    "cluster_similarity_threshold": cluster_threshold,
    "largest_cluster_size": max(cluster_sizes) if cluster_sizes else 0,
    "singleton_clusters": sum(1 for size in cluster_sizes if size == 1),
    "pairwise_comparisons": len(pairwise_rows),
    "mean_pairwise_similarity": mean([parse_float(row.get("analog_pairwise_tanimoto_similarity"), 0.0) for row in pairwise_rows]),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_clustering_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_clustering_summary.json", summary)

summary_preview_fields = [
    "cluster_id",
    "cluster_rank",
    "cluster_size",
    "cluster_top_ranked_candidate_id",
    "cluster_top_ranked_pref_name",
    "cluster_top_composite_rank_score",
    "cluster_medoid_candidate_id",
    "cluster_mean_query_similarity",
    "cluster_mean_intra_similarity",
    "cluster_members_with_activity",
]

member_preview_fields = [
    "cluster_id",
    "cluster_rank",
    "cluster_member_role",
    "analog_rank",
    "analog_candidate_id",
    "analog_pref_name",
    "analog_composite_rank_score",
    "local_tanimoto_similarity",
    "similarity_to_cluster_medoid",
    "chembl_activity_record_count",
    "best_target_name",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Analog chemical-space clustering</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Analog chemical-space clustering</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Cluster summary</h2>
{table_html(cluster_summary_rows, summary_preview_fields, max_rows=100)}
<h2>Clustered analog preview</h2>
{table_html(clustered_rows, member_preview_fields, max_rows=150)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_clustering_report.html").write_text(html, encoding="utf-8")

print("Analog chemical-space clustering complete.")
print("Status:", status)
print("Ranked analogs input:", len(ranked_rows))
print("Clustered analogs:", len(valid_rows))
print("Clusters:", len(cluster_summary_rows))
print("Cluster similarity threshold:", number_string(cluster_threshold))
print("Largest cluster size:", summary["largest_cluster_size"])
print("Singleton clusters:", summary["singleton_clusters"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_clusters/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog clustering failed. See data/processed/analog_clustering_issues.csv")