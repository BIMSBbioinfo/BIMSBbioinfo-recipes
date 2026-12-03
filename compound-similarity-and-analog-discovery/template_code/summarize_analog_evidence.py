#!/usr/bin/env python3
# language: python

import csv
import json
from collections import Counter
from pathlib import Path

node_version = "summarize_analog_evidence_v1.1"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_evidence")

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


def parse_bool(x):
    return clean(x).upper() in {"TRUE", "T", "YES", "Y", "1"}


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def split_semicolon(x):
    value = clean(x)
    if is_blank(value):
        return []
    return [v.strip() for v in value.split(";") if v.strip()]


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def normalize_existing_flag(flag):
    replacements = {
        "no_activity_record_passing_all_preferred_filters": "activity_available_but_not_preferred",
    }
    return replacements.get(clean(flag), clean(flag))


def activity_counts(row):
    acts = parse_int(row.get("chembl_activity_record_count"), 0) or 0
    preferred = parse_int(row.get("preferred_activity_record_count"), 0) or 0
    standardized = parse_int(row.get("standardized_potency_activity_count"), 0)
    if standardized is None:
        standardized = 1 if not is_blank(row.get("best_standard_potency_nM")) else 0
    missing_conf = parse_int(row.get("confidence_metadata_missing_activity_count"), 0) or 0
    return acts, preferred, standardized, missing_conf


def make_review_flags(row):
    flags = []

    for flag in split_semicolon(row.get("ranking_review_flags")):
        normalized = normalize_existing_flag(flag)
        if normalized:
            flags.append(normalized)

    if parse_bool(row.get("possible_query_connectivity_match")):
        flags.append("possible_query_connectivity_match")

    if parse_float(row.get("local_tanimoto_similarity"), 0) >= 0.95:
        flags.append("very_close_to_query")

    acts, preferred, standardized, missing_conf = activity_counts(row)
    status = clean(row.get("bioactivity_annotation_status"))
    has_chembl = parse_bool(row.get("has_chembl_id")) or not is_blank(row.get("primary_chembl_id"))

    if status == "no_chembl_id" or not has_chembl:
        flags.append("no_chembl_id")
    elif status == "chembl_id_without_activity" or acts == 0:
        flags.append("chembl_id_without_activity")
    elif preferred == 0:
        if standardized > 0:
            flags.append("activity_available_but_not_preferred")
        elif missing_conf > 0:
            flags.append("activity_confidence_metadata_missing")
        else:
            flags.append("activity_available_without_standardized_potency")

    best_target = clean(row.get("best_target_name")).lower()
    if best_target in {"non-protein target", "no relevant target", "nucleic acid"}:
        flags.append("non_protein_or_uncurated_activity_target")

    if parse_float(row.get("molecular_weight"), 0) > 700:
        flags.append("high_molecular_weight")

    if parse_float(row.get("clogp"), 0) > 5:
        flags.append("high_clogp")

    if parse_float(row.get("tpsa"), 0) > 140:
        flags.append("high_tpsa")

    if clean(row.get("black_box_warning")) in {"1", "True", "TRUE", "true"}:
        flags.append("black_box_warning")

    if parse_float(row.get("property_completeness_fraction"), 0) < 0.75:
        flags.append("incomplete_property_annotation")

    return ";".join(unique_preserve(flags))


def make_short_rationale(row):
    pieces = []

    rank = clean(row.get("analog_rank"))
    score = clean(row.get("analog_composite_rank_score"))
    sim = clean(row.get("local_tanimoto_similarity"))

    if rank:
        pieces.append(f"rank {rank}")
    if score:
        pieces.append(f"composite score {score}")
    if sim:
        pieces.append(f"local Tanimoto {sim}")

    sources = clean(row.get("analog_sources"))
    if sources:
        pieces.append(f"sources: {sources}")

    acts, preferred, standardized, _ = activity_counts(row)
    target = clean(row.get("best_target_name"))
    potency = clean(row.get("best_standard_potency_nM"))

    if acts > 0:
        if preferred > 0:
            pieces.append(f"{acts} ChEMBL activity rows, {preferred} preferred")
        elif standardized > 0:
            pieces.append(f"{acts} ChEMBL activity rows, none passing all preferred filters")
        else:
            pieces.append(f"{acts} ChEMBL activity rows")
        if target and potency:
            pieces.append(f"best {potency} nM at {target}")
        elif target:
            pieces.append(f"best target {target}")
    else:
        pieces.append("no retrieved ChEMBL activity rows")

    cluster = clean(row.get("cluster_id"))
    role = clean(row.get("cluster_member_role"))
    if cluster:
        pieces.append(f"{cluster} {role}")

    return "; ".join(pieces)


def activity_depth(row):
    acts, preferred, standardized, missing_conf = activity_counts(row)

    if preferred > 0:
        return "preferred_activity_available"
    if acts > 0 and standardized > 0:
        return "standardized_activity_available_not_preferred"
    if acts > 0 and missing_conf > 0:
        return "activity_available_confidence_metadata_missing"
    if acts > 0:
        return "activity_available_without_standardized_potency"
    if clean(row.get("has_chembl_id")).upper() == "TRUE":
        return "chembl_id_without_activity"
    return "no_chembl_id"


cluster_path = processed_dir / "analog_clusters.tsv"
cluster_summary_path = processed_dir / "analog_cluster_summary.tsv"
activity_path = processed_dir / "chembl_analog_activity_retrieved.tsv"

if not cluster_path.exists():
    add_issue("ERROR", "analog_clusters_available", str(cluster_path), "Run Cluster Analog Chemical Space before this node.")

if not cluster_summary_path.exists():
    add_issue("ERROR", "analog_cluster_summary_available", str(cluster_summary_path), "Run Cluster Analog Chemical Space before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_evidence_summary_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog evidence summarization failed before reading inputs.")

clustered_rows = read_tsv(cluster_path)
cluster_summary_rows = read_tsv(cluster_summary_path)
activity_rows = read_tsv(activity_path) if activity_path.exists() else []

ranked_rows = [
    dict(row)
    for row in clustered_rows
    if clean(row.get("analog_ranking_status")) == "ranked"
]

if not ranked_rows:
    add_issue("ERROR", "ranked_clustered_analogs_available", str(cluster_path), "No ranked clustered analogs are available.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_evidence_summary_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog evidence summarization failed. See data/processed/analog_evidence_summary_issues.csv")

ranked_rows = sorted(
    ranked_rows,
    key=lambda row: (
        parse_int(row.get("analog_rank"), 10**9),
        clean(row.get("analog_candidate_id")),
    ),
)

top_analog_rows = []
for row in ranked_rows:
    top_analog_rows.append({
        "analog_rank": clean(row.get("analog_rank")),
        "analog_candidate_id": clean(row.get("analog_candidate_id")),
        "analog_pref_name": clean(row.get("analog_pref_name")),
        "primary_chembl_id": clean(row.get("primary_chembl_id")),
        "primary_pubchem_cid": clean(row.get("primary_pubchem_cid")),
        "standardized_inchikey": clean(row.get("standardized_inchikey")),
        "standardized_canonical_smiles": clean(row.get("standardized_canonical_smiles")),
        "analog_composite_rank_score": clean(row.get("analog_composite_rank_score")),
        "local_tanimoto_similarity": clean(row.get("local_tanimoto_similarity")),
        "best_public_similarity_fraction": clean(row.get("best_public_similarity_fraction")),
        "analog_source_count": clean(row.get("analog_source_count")),
        "analog_sources": clean(row.get("analog_sources")),
        "cluster_id": clean(row.get("cluster_id")),
        "cluster_rank": clean(row.get("cluster_rank")),
        "cluster_member_role": clean(row.get("cluster_member_role")),
        "nearest_ranked_neighbor_similarity": clean(row.get("nearest_ranked_neighbor_similarity")),
        "molecular_formula": clean(row.get("molecular_formula")),
        "molecular_weight": clean(row.get("molecular_weight")),
        "clogp": clean(row.get("clogp")),
        "tpsa": clean(row.get("tpsa")),
        "hbd": clean(row.get("hbd")),
        "hba": clean(row.get("hba")),
        "rotatable_bonds": clean(row.get("rotatable_bonds")),
        "qed": clean(row.get("qed")),
        "chembl_activity_record_count": clean(row.get("chembl_activity_record_count")),
        "preferred_activity_record_count": clean(row.get("preferred_activity_record_count")),
        "standardized_potency_activity_count": clean(row.get("standardized_potency_activity_count")),
        "confidence_metadata_missing_activity_count": clean(row.get("confidence_metadata_missing_activity_count")),
        "best_standard_potency_nM": clean(row.get("best_standard_potency_nM")),
        "best_pchembl_value": clean(row.get("best_pchembl_value")),
        "best_activity_type": clean(row.get("best_activity_type")),
        "best_target_name": clean(row.get("best_target_name")),
        "best_assay_confidence_score": clean(row.get("best_assay_confidence_score")),
        "activity_target_names": clean(row.get("activity_target_names")),
        "mechanism_summary": clean(row.get("mechanism_summary")),
        "max_clinical_phase": clean(row.get("max_clinical_phase")),
        "bioactivity_annotation_status": clean(row.get("bioactivity_annotation_status")),
        "activity_evidence_depth": activity_depth(row),
        "review_flags": make_review_flags(row),
        "selection_rationale": make_short_rationale(row),
    })

representative_rows = []
seen_clusters = set()

for row in ranked_rows:
    cluster_id = clean(row.get("cluster_id"))
    role = clean(row.get("cluster_member_role"))
    if not cluster_id or cluster_id in seen_clusters:
        continue

    if "top_ranked" not in role:
        candidates = [
            candidate
            for candidate in ranked_rows
            if clean(candidate.get("cluster_id")) == cluster_id
        ]
        candidates = sorted(candidates, key=lambda candidate: parse_int(candidate.get("analog_rank"), 10**9))
        row = candidates[0]

    seen_clusters.add(cluster_id)

    representative_rows.append({
        "cluster_id": cluster_id,
        "cluster_rank": clean(row.get("cluster_rank")),
        "representative_candidate_id": clean(row.get("analog_candidate_id")),
        "representative_pref_name": clean(row.get("analog_pref_name")),
        "representative_role": clean(row.get("cluster_member_role")),
        "analog_rank": clean(row.get("analog_rank")),
        "analog_composite_rank_score": clean(row.get("analog_composite_rank_score")),
        "local_tanimoto_similarity": clean(row.get("local_tanimoto_similarity")),
        "cluster_size": clean(row.get("cluster_size")),
        "cluster_mean_query_similarity": clean(row.get("cluster_mean_query_similarity")),
        "cluster_mean_intra_similarity": clean(row.get("cluster_mean_intra_similarity")),
        "chembl_activity_record_count": clean(row.get("chembl_activity_record_count")),
        "preferred_activity_record_count": clean(row.get("preferred_activity_record_count")),
        "best_standard_potency_nM": clean(row.get("best_standard_potency_nM")),
        "best_target_name": clean(row.get("best_target_name")),
        "molecular_weight": clean(row.get("molecular_weight")),
        "clogp": clean(row.get("clogp")),
        "tpsa": clean(row.get("tpsa")),
        "qed": clean(row.get("qed")),
        "review_flags": make_review_flags(row),
        "selection_rationale": make_short_rationale(row),
    })

review_rows = [
    row for row in top_analog_rows
    if not is_blank(row.get("review_flags"))
]

activity_summary = {}
for row in activity_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    activity_summary.setdefault(candidate_id, []).append(row)

top_activity_rows = []
for row in ranked_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    activities = activity_summary.get(candidate_id, [])[:5]
    for activity in activities:
        top_activity_rows.append({
            "analog_rank": clean(row.get("analog_rank")),
            "analog_candidate_id": candidate_id,
            "analog_pref_name": clean(row.get("analog_pref_name")),
            "molecule_chembl_id": clean(activity.get("molecule_chembl_id")),
            "activity_id": clean(activity.get("activity_id")),
            "assay_chembl_id": clean(activity.get("assay_chembl_id")),
            "assay_type": clean(activity.get("assay_type")),
            "assay_confidence_score": clean(activity.get("assay_confidence_score")),
            "assay_confidence_description": clean(activity.get("assay_confidence_description")),
            "target_chembl_id": clean(activity.get("target_chembl_id")),
            "target_pref_name": clean(activity.get("target_pref_name")),
            "target_organism": clean(activity.get("target_organism")),
            "target_confidence_score": clean(activity.get("target_confidence_score")),
            "target_confidence_score_source": clean(activity.get("target_confidence_score_source")),
            "standard_type": clean(activity.get("standard_type")),
            "standard_relation": clean(activity.get("standard_relation")),
            "standard_value": clean(activity.get("standard_value")),
            "standard_units": clean(activity.get("standard_units")),
            "standard_value_nM": clean(activity.get("standard_value_nM")),
            "pchembl_value": clean(activity.get("pchembl_value")),
            "passes_preferred_filters": clean(activity.get("passes_preferred_filters")),
            "activity_quality_tier": clean(activity.get("activity_quality_tier")),
        })

property_fields = ["molecular_weight", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds", "qed"]
property_summary_rows = []

for field in property_fields:
    values = [parse_float(row.get(field)) for row in ranked_rows if parse_float(row.get(field)) is not None]
    if values:
        values_sorted = sorted(values)
        mid = len(values_sorted) // 2
        median = values_sorted[mid] if len(values_sorted) % 2 else (values_sorted[mid - 1] + values_sorted[mid]) / 2
        property_summary_rows.append({
            "property": field,
            "n": len(values),
            "min": number_string(min(values)),
            "median": number_string(median),
            "mean": number_string(sum(values) / len(values)),
            "max": number_string(max(values)),
        })
    else:
        property_summary_rows.append({
            "property": field,
            "n": 0,
            "min": "",
            "median": "",
            "mean": "",
            "max": "",
        })

flag_counter = Counter()
for row in review_rows:
    for flag in split_semicolon(row.get("review_flags")):
        flag_counter[flag] += 1

review_flag_summary_rows = [
    {
        "review_flag": flag,
        "flagged_analogs": count,
        "description": {
            "activity_available_but_not_preferred": "Activity records exist, but none passes all preferred filters.",
            "activity_available_without_standardized_potency": "Activity annotations exist, but no standardized potency value is available.",
            "activity_confidence_metadata_missing": "Activity exists, but confidence metadata is missing.",
            "chembl_id_without_activity": "The analog has a ChEMBL ID but no retained activity rows.",
            "no_chembl_id": "No ChEMBL molecule identifier was available for activity retrieval.",
            "non_protein_or_uncurated_activity_target": "The best activity target is non-protein, nucleic-acid, or otherwise uncurated.",
            "very_close_to_query": "The analog is extremely close to the query compound.",
            "high_molecular_weight": "Molecular weight is above the configured review threshold.",
            "high_clogp": "Calculated logP is above the configured review threshold.",
            "high_tpsa": "TPSA is above the configured review threshold.",
            "black_box_warning": "A black-box warning annotation was found.",
            "incomplete_property_annotation": "Basic property annotation is incomplete.",
        }.get(flag, "Review flag generated by upstream ranking or evidence logic."),
    }
    for flag, count in sorted(flag_counter.items(), key=lambda item: (-item[1], item[0]))
]

top_fields = list(top_analog_rows[0].keys()) if top_analog_rows else []
rep_fields = list(representative_rows[0].keys()) if representative_rows else []
activity_fields = list(top_activity_rows[0].keys()) if top_activity_rows else [
    "analog_rank", "analog_candidate_id", "analog_pref_name", "molecule_chembl_id",
    "activity_id", "assay_chembl_id", "assay_type", "assay_confidence_score",
    "assay_confidence_description", "target_chembl_id", "target_pref_name",
    "target_organism", "target_confidence_score", "target_confidence_score_source",
    "standard_type", "standard_relation", "standard_value", "standard_units",
    "standard_value_nM", "pchembl_value", "passes_preferred_filters",
    "activity_quality_tier",
]
property_fields_out = ["property", "n", "min", "median", "mean", "max"]
flag_summary_fields = ["review_flag", "flagged_analogs", "description"]

write_tsv(processed_dir / "analog_evidence_summary.tsv", top_analog_rows, top_fields)
write_tsv(processed_dir / "analog_cluster_representatives.tsv", representative_rows, rep_fields)
write_tsv(processed_dir / "analog_review_flags.tsv", review_rows, top_fields)
write_tsv(processed_dir / "analog_review_flag_summary.tsv", review_flag_summary_rows, flag_summary_fields)
write_tsv(processed_dir / "top_analog_activity_evidence.tsv", top_activity_rows, activity_fields)
write_tsv(processed_dir / "analog_property_summary.tsv", property_summary_rows, property_fields_out)

write_tsv(cached_dir / "analog_evidence_summary.tsv", top_analog_rows, top_fields)
write_tsv(cached_dir / "analog_cluster_representatives.tsv", representative_rows, rep_fields)
write_tsv(cached_dir / "analog_review_flags.tsv", review_rows, top_fields)
write_tsv(cached_dir / "analog_review_flag_summary.tsv", review_flag_summary_rows, flag_summary_fields)
write_tsv(cached_dir / "top_analog_activity_evidence.tsv", top_activity_rows, activity_fields)
write_tsv(cached_dir / "analog_property_summary.tsv", property_summary_rows, property_fields_out)

write_csv(outputs_dir / "analog_evidence_summary.csv", top_analog_rows, top_fields)
write_csv(outputs_dir / "analog_cluster_representatives.csv", representative_rows, rep_fields)
write_csv(outputs_dir / "analog_review_flags.csv", review_rows, top_fields)
write_csv(outputs_dir / "analog_review_flag_summary.csv", review_flag_summary_rows, flag_summary_fields)
write_csv(outputs_dir / "top_analog_activity_evidence.csv", top_activity_rows, activity_fields)

if not top_activity_rows:
    add_issue("WARNING", "top_activity_evidence_available", "chembl_analog_activity_retrieved.tsv", "No top analog activity evidence rows were available.")

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_evidence_summary_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "ranked_analogs": len(ranked_rows),
    "evidence_summary_rows": len(top_analog_rows),
    "cluster_representatives": len(representative_rows),
    "review_flagged_analogs": len(review_rows),
    "top_activity_evidence_rows": len(top_activity_rows),
    "clusters": len(cluster_summary_rows),
    "preferred_activity_available_analogs": sum(
        1 for row in top_analog_rows
        if row.get("activity_evidence_depth") == "preferred_activity_available"
    ),
    "standardized_activity_not_preferred_analogs": sum(
        1 for row in top_analog_rows
        if row.get("activity_evidence_depth") == "standardized_activity_available_not_preferred"
    ),
    "top_analog": top_analog_rows[0]["analog_candidate_id"] if top_analog_rows else "",
    "top_analog_name": top_analog_rows[0]["analog_pref_name"] if top_analog_rows else "",
    "top_local_tanimoto_similarity": top_analog_rows[0]["local_tanimoto_similarity"] if top_analog_rows else "",
    "top_composite_rank_score": top_analog_rows[0]["analog_composite_rank_score"] if top_analog_rows else "",
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_evidence_summary_metrics.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_evidence_summary_metrics.json", summary)

preview_fields = [
    "analog_rank",
    "analog_candidate_id",
    "analog_pref_name",
    "analog_composite_rank_score",
    "local_tanimoto_similarity",
    "cluster_id",
    "cluster_member_role",
    "chembl_activity_record_count",
    "preferred_activity_record_count",
    "activity_evidence_depth",
    "best_standard_potency_nM",
    "best_target_name",
    "review_flags",
    "selection_rationale",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Analog evidence summary</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Analog evidence summary</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Ranked analog evidence</h2>
{table_html(top_analog_rows, preview_fields, max_rows=120)}
<h2>Review flag summary</h2>
{table_html(review_flag_summary_rows, flag_summary_fields, max_rows=80)}
<h2>Cluster representatives</h2>
{table_html(representative_rows, rep_fields, max_rows=80)}
<h2>Property summary</h2>
{table_html(property_summary_rows, property_fields_out)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_evidence_summary_report.html").write_text(html, encoding="utf-8")

print("Analog evidence summarization complete.")
print("Status:", status)
print("Ranked analogs:", len(ranked_rows))
print("Evidence summary rows:", len(top_analog_rows))
print("Cluster representatives:", len(representative_rows))
print("Review-flagged analogs:", len(review_rows))
print("Preferred-activity analogs:", summary["preferred_activity_available_analogs"])
print("Standardized non-preferred activity analogs:", summary["standardized_activity_not_preferred_analogs"])
print("Top activity evidence rows:", len(top_activity_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_evidence/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog evidence summarization failed. See data/processed/analog_evidence_summary_issues.csv")