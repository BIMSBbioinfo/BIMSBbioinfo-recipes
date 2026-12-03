#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "apply_similarity_thresholds_and_rank_analogs_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_ranking")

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


def parse_bool(x):
    return clean(x).upper() in {"TRUE", "T", "YES", "Y", "1"}


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def bitstring_to_set(bitstring):
    bitstring = clean(bitstring)
    return {idx for idx, value in enumerate(bitstring) if value == "1"}


def tanimoto_sets(a, b):
    union = len(a.union(b))
    if union == 0:
        return 0.0
    return len(a.intersection(b)) / union


def load_default_rules():
    return [
        {
            "rule_name": "local_similarity",
            "field": "local_tanimoto_similarity",
            "direction": "descending",
            "weight": "0.45",
            "required": "TRUE",
            "description": "Primary rank signal; recomputed locally with the recorded RDKit fingerprint method.",
        },
        {
            "rule_name": "public_source_support",
            "field": "analog_source_count",
            "direction": "descending",
            "weight": "0.15",
            "required": "FALSE",
            "description": "Analog candidates found by multiple sources are more robust retrieval hits.",
        },
        {
            "rule_name": "best_potency",
            "field": "best_standard_potency_nM",
            "direction": "ascending",
            "weight": "0.15",
            "required": "FALSE",
            "description": "When ChEMBL activity exists, lower potency values are ranked higher.",
        },
        {
            "rule_name": "activity_record_count",
            "field": "chembl_activity_record_count",
            "direction": "descending",
            "weight": "0.10",
            "required": "FALSE",
            "description": "More measured activity records improve annotation depth but do not prove quality alone.",
        },
        {
            "rule_name": "clinical_phase",
            "field": "max_clinical_phase",
            "direction": "descending",
            "weight": "0.05",
            "required": "FALSE",
            "description": "Clinical precedent can be informative but should not dominate structural similarity.",
        },
        {
            "rule_name": "property_completeness",
            "field": "property_completeness_fraction",
            "direction": "descending",
            "weight": "0.05",
            "required": "FALSE",
            "description": "Candidates with complete structure/property annotation are easier to review.",
        },
        {
            "rule_name": "novelty_penalty",
            "field": "nearest_ranked_neighbor_similarity",
            "direction": "ascending",
            "weight": "0.05",
            "required": "FALSE",
            "description": "Among otherwise similar candidates, prefer less redundant analogs.",
        },
    ]


def load_rules(path):
    if not Path(path).exists():
        add_issue("WARNING", "ranking_rules_available", str(path), "Validated ranking-rule table not found; using built-in defaults.")
        return load_default_rules()

    rows = read_tsv(path)
    required_cols = {"rule_name", "field", "direction", "weight", "required"}
    if not rows or not required_cols.issubset(set(rows[0].keys())):
        add_issue("WARNING", "ranking_rules_format", str(path), "Ranking-rule table is empty or malformed; using built-in defaults.")
        return load_default_rules()

    usable = []
    for row in rows:
        weight = parse_float(row.get("weight"))
        direction = clean(row.get("direction")).lower()
        field = clean(row.get("field"))
        rule_name = clean(row.get("rule_name"))

        if is_blank(rule_name) or is_blank(field) or weight is None or weight < 0 or direction not in {"ascending", "descending"}:
            add_issue("WARNING", "ranking_rule_usable", rule_name, "Skipping malformed ranking rule.")
            continue

        usable.append({
            "rule_name": rule_name,
            "field": field,
            "direction": direction,
            "weight": number_string(weight),
            "required": clean(row.get("required")),
            "description": clean(row.get("description")),
        })

    if not usable:
        add_issue("WARNING", "ranking_rules_usable", str(path), "No usable ranking rules found; using built-in defaults.")
        return load_default_rules()

    return usable


def normalize_values(rows, field, direction):
    numeric_values = []
    for row in rows:
        value = parse_float(row.get(field))
        if value is not None and math.isfinite(value):
            numeric_values.append(value)

    if not numeric_values:
        return {}

    min_value = min(numeric_values)
    max_value = max(numeric_values)

    out = {}
    for row in rows:
        candidate_id = clean(row.get("analog_candidate_id"))
        value = parse_float(row.get(field))

        if value is None or not math.isfinite(value):
            out[candidate_id] = None
            continue

        if max_value == min_value:
            out[candidate_id] = 1.0
        elif direction == "descending":
            out[candidate_id] = (value - min_value) / (max_value - min_value)
        else:
            out[candidate_id] = (max_value - value) / (max_value - min_value)

    return out


def make_rationale(row):
    pieces = []

    sim = clean(row.get("local_tanimoto_similarity"))
    if sim:
        pieces.append(f"local Tanimoto {sim}")

    sources = clean(row.get("analog_source_count"))
    source_names = clean(row.get("analog_sources"))
    if sources:
        pieces.append(f"{sources} source(s): {source_names}")

    activity_count = clean(row.get("chembl_activity_record_count"))
    potency = clean(row.get("best_standard_potency_nM"))
    target = clean(row.get("best_target_name"))
    if activity_count and activity_count != "0":
        if potency:
            pieces.append(f"{activity_count} ChEMBL activity row(s), best potency {potency} nM")
        else:
            pieces.append(f"{activity_count} ChEMBL activity row(s)")
    if target:
        pieces.append(f"best annotated target: {target}")

    phase = clean(row.get("max_clinical_phase"))
    if phase:
        pieces.append(f"max clinical phase {phase}")

    if parse_bool(row.get("possible_query_connectivity_match")):
        pieces.append("possible query-connectivity match; review for isotope/same-scaffold duplicate")

    return "; ".join(pieces) if pieces else "Ranked from local similarity and available annotation fields."


similarity_path = processed_dir / "analog_local_similarity_scores.tsv"
rules_path = processed_dir / "analog_ranking_rules_validated.tsv"

if not similarity_path.exists():
    add_issue("ERROR", "local_similarity_scores_available", str(similarity_path), "Run Compute Local Similarity Scores before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_ranking_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog ranking failed before reading inputs.")

similarity_rows = read_tsv(similarity_path)
ranking_rules = load_rules(rules_path)

if not similarity_rows:
    add_issue("ERROR", "local_similarity_scores_nonempty", str(similarity_path), "Local similarity score table is empty.")

rankable_rows = [
    dict(row)
    for row in similarity_rows
    if clean(row.get("similarity_status")) == "calculated" and parse_bool(row.get("local_similarity_pass"))
]

below_threshold_rows = [
    dict(row)
    for row in similarity_rows
    if clean(row.get("similarity_status")) == "calculated" and not parse_bool(row.get("local_similarity_pass"))
]

not_comparable_rows = [
    dict(row)
    for row in similarity_rows
    if clean(row.get("similarity_status")) != "calculated"
]

if not rankable_rows:
    add_issue("WARNING", "rankable_analogs_available", "local_similarity_pass", "No analogs passed the local RDKit similarity threshold.")

bitsets = {}
for row in rankable_rows:
    bitsets[clean(row.get("analog_candidate_id"))] = bitstring_to_set(row.get("fingerprint_bitstring"))

for row in rankable_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    this_bits = bitsets.get(candidate_id, set())

    nearest_id = ""
    nearest_similarity = None

    for other_id, other_bits in bitsets.items():
        if other_id == candidate_id:
            continue
        sim = tanimoto_sets(this_bits, other_bits)
        if nearest_similarity is None or sim > nearest_similarity:
            nearest_similarity = sim
            nearest_id = other_id

    if nearest_similarity is None:
        nearest_similarity = 0.0

    row["nearest_ranked_neighbor_id"] = nearest_id
    row["nearest_ranked_neighbor_similarity"] = number_string(nearest_similarity)

for row in below_threshold_rows + not_comparable_rows:
    row["nearest_ranked_neighbor_id"] = ""
    row["nearest_ranked_neighbor_similarity"] = ""

normalizers = {}
for rule in ranking_rules:
    normalizers[rule["rule_name"]] = normalize_values(rankable_rows, rule["field"], rule["direction"])

component_rows = []
ranked_rows = []

configured_weight_total = sum(parse_float(rule.get("weight"), 0.0) or 0.0 for rule in ranking_rules)

for row in rankable_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    weighted_total = 0.0
    missing_required = False
    component_columns = {}

    for rule in ranking_rules:
        rule_name = clean(rule.get("rule_name"))
        field = clean(rule.get("field"))
        direction = clean(rule.get("direction")).lower()
        weight = parse_float(rule.get("weight"), 0.0) or 0.0
        required = parse_bool(rule.get("required"))

        raw_value = clean(row.get(field))
        numeric_raw = parse_float(raw_value)
        normalized = normalizers.get(rule_name, {}).get(candidate_id)

        missing_value = normalized is None
        if missing_value:
            normalized = 0.0
            if required:
                missing_required = True

        weighted = normalized * weight
        weighted_total += weighted

        component_columns[f"rank_component_{rule_name}"] = number_string(weighted)
        component_columns[f"rank_component_{rule_name}_normalized"] = number_string(normalized)

        component_rows.append({
            "analog_candidate_id": candidate_id,
            "analog_pref_name": clean(row.get("analog_pref_name")),
            "rule_name": rule_name,
            "field": field,
            "direction": direction,
            "weight": number_string(weight),
            "raw_value": raw_value,
            "normalized_value": number_string(normalized),
            "weighted_score": number_string(weighted),
            "missing_value": str(missing_value).upper(),
            "required": str(required).upper(),
            "description": clean(rule.get("description")),
        })

    ranking_status = "ranked"
    if missing_required:
        ranking_status = "not_ranked_missing_required_ranking_value"
        add_issue("WARNING", "required_ranking_value_available", candidate_id, "A required ranking-rule field was missing.")

    review_flags = []
    if parse_bool(row.get("possible_query_connectivity_match")):
        review_flags.append("possible_query_connectivity_match")
    if clean(row.get("bioactivity_annotation_status")) == "no_chembl_id":
        review_flags.append("no_chembl_id")
    elif clean(row.get("bioactivity_annotation_status")) == "chembl_id_without_activity":
        review_flags.append("chembl_id_without_activity")
    if clean(row.get("preferred_activity_record_count")) in {"", "0"}:
        review_flags.append("no_activity_record_passing_all_preferred_filters")

    out = dict(row)
    out.update(component_columns)
    out.update({
        "analog_ranking_status": ranking_status,
        "analog_rank": "",
        "analog_composite_rank_score": number_string(weighted_total * 100.0),
        "ranking_weight_total_configured": number_string(configured_weight_total),
        "ranking_rule_version": node_version,
        "ranking_review_flags": ";".join(review_flags),
        "ranking_rationale": make_rationale(row),
    })
    ranked_rows.append(out)

ranked_rows = sorted(
    ranked_rows,
    key=lambda row: (
        clean(row.get("analog_ranking_status")) != "ranked",
        -(parse_float(row.get("analog_composite_rank_score"), -1.0) or -1.0),
        -(parse_float(row.get("local_tanimoto_similarity"), -1.0) or -1.0),
        clean(row.get("analog_candidate_id")),
    ),
)

rank_counter = 1
for row in ranked_rows:
    if row.get("analog_ranking_status") == "ranked":
        row["analog_rank"] = rank_counter
        rank_counter += 1

non_ranked_rows = []
for row in below_threshold_rows:
    out = dict(row)
    out.update({
        "analog_ranking_status": "below_local_similarity_threshold",
        "analog_rank": "",
        "analog_composite_rank_score": "",
        "ranking_weight_total_configured": number_string(configured_weight_total),
        "ranking_rule_version": node_version,
        "ranking_review_flags": "",
        "ranking_rationale": "Below configured local RDKit similarity threshold.",
    })
    non_ranked_rows.append(out)

for row in not_comparable_rows:
    out = dict(row)
    out.update({
        "analog_ranking_status": "not_comparable",
        "analog_rank": "",
        "analog_composite_rank_score": "",
        "ranking_weight_total_configured": number_string(configured_weight_total),
        "ranking_rule_version": node_version,
        "ranking_review_flags": "",
        "ranking_rationale": clean(row.get("similarity_message")) or "Fingerprint was not comparable.",
    })
    non_ranked_rows.append(out)

all_output_rows = ranked_rows + non_ranked_rows

base_fields = list(similarity_rows[0].keys()) if similarity_rows else []
dynamic_component_fields = []
for rule in ranking_rules:
    rule_name = clean(rule.get("rule_name"))
    dynamic_component_fields.extend([
        f"rank_component_{rule_name}",
        f"rank_component_{rule_name}_normalized",
    ])

extra_fields = [
    "nearest_ranked_neighbor_id",
    "nearest_ranked_neighbor_similarity",
] + dynamic_component_fields + [
    "analog_ranking_status",
    "analog_rank",
    "analog_composite_rank_score",
    "ranking_weight_total_configured",
    "ranking_rule_version",
    "ranking_review_flags",
    "ranking_rationale",
]

fields = list(dict.fromkeys(base_fields + extra_fields))

component_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "rule_name",
    "field",
    "direction",
    "weight",
    "raw_value",
    "normalized_value",
    "weighted_score",
    "missing_value",
    "required",
    "description",
]

write_tsv(processed_dir / "ranked_analog_candidates_all.tsv", all_output_rows, fields)
write_tsv(processed_dir / "ranked_analogs.tsv", ranked_rows, fields)
write_tsv(processed_dir / "analog_ranking_component_scores.tsv", component_rows, component_fields)

write_tsv(cached_dir / "ranked_analog_candidates_all.tsv", all_output_rows, fields)
write_tsv(cached_dir / "ranked_analogs.tsv", ranked_rows, fields)
write_tsv(cached_dir / "analog_ranking_component_scores.tsv", component_rows, component_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_ranking_issues.csv", issues, ["severity", "check_name", "item", "message"])

top_score = parse_float(ranked_rows[0].get("analog_composite_rank_score")) if ranked_rows else None
top_similarity = parse_float(ranked_rows[0].get("local_tanimoto_similarity")) if ranked_rows else None

summary = {
    "status": status,
    "node_version": node_version,
    "input_analogs": len(similarity_rows),
    "local_similarity_pass_analogs": len(rankable_rows),
    "ranked_analogs": sum(1 for row in ranked_rows if row.get("analog_ranking_status") == "ranked"),
    "below_threshold_analogs": len(below_threshold_rows),
    "not_comparable_analogs": len(not_comparable_rows),
    "ranking_rules": len(ranking_rules),
    "configured_weight_total": configured_weight_total,
    "top_composite_rank_score": top_score,
    "top_local_tanimoto_similarity": top_similarity,
    "possible_query_connectivity_matches_ranked": sum(1 for row in ranked_rows if parse_bool(row.get("possible_query_connectivity_match"))),
    "ranked_with_activity": sum(1 for row in ranked_rows if parse_float(row.get("chembl_activity_record_count"), 0) > 0),
    "ranked_with_chembl_id": sum(1 for row in ranked_rows if parse_bool(row.get("has_chembl_id"))),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_ranking_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_ranking_summary.json", summary)

preview_fields = [
    "analog_rank",
    "analog_candidate_id",
    "analog_pref_name",
    "analog_composite_rank_score",
    "local_tanimoto_similarity",
    "best_public_similarity_fraction",
    "analog_source_count",
    "chembl_activity_record_count",
    "best_standard_potency_nM",
    "best_target_name",
    "max_clinical_phase",
    "nearest_ranked_neighbor_similarity",
    "ranking_review_flags",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Ranked analog candidates</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Ranked analog candidates</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Ranked analogs</h2>
{table_html(ranked_rows, preview_fields, max_rows=120)}
<h2>Ranking components</h2>
{table_html(component_rows, component_fields, max_rows=200)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_ranking_report.html").write_text(html, encoding="utf-8")

print("Analog ranking complete.")
print("Status:", status)
print("Input analogs:", len(similarity_rows))
print("Local similarity pass analogs:", len(rankable_rows))
print("Ranked analogs:", summary["ranked_analogs"])
print("Below-threshold analogs:", len(below_threshold_rows))
print("Ranking rules:", len(ranking_rules))
print("Top composite rank score:", number_string(top_score))
print("Top local Tanimoto similarity:", number_string(top_similarity))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_ranking/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog ranking failed. See data/processed/analog_ranking_issues.csv")