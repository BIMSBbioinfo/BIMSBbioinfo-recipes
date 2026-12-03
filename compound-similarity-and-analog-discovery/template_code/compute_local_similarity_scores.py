#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "compute_local_similarity_scores_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_similarity")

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


def number_string(x, digits=6):
    try:
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def int_string(x):
    try:
        return str(int(float(x)))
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


def is_valid_bitstring(bitstring):
    bitstring = clean(bitstring)
    return bitstring != "" and all(value in {"0", "1"} for value in bitstring)


def similarity_from_bitsets(query_bits, analog_bits):
    shared = len(query_bits.intersection(analog_bits))
    query_count = len(query_bits)
    analog_count = len(analog_bits)
    union_count = len(query_bits.union(analog_bits))

    tanimoto = shared / union_count if union_count else 0.0
    dice = (2.0 * shared) / (query_count + analog_count) if (query_count + analog_count) else 0.0
    cosine = shared / math.sqrt(query_count * analog_count) if query_count and analog_count else 0.0

    return {
        "shared_on_bit_count": shared,
        "query_on_bit_count": query_count,
        "analog_on_bit_count": analog_count,
        "union_on_bit_count": union_count,
        "local_tanimoto_similarity": tanimoto,
        "local_dice_similarity": dice,
        "local_cosine_similarity": cosine,
        "local_distance": 1.0 - tanimoto,
    }


query_path = processed_dir / "query_fingerprint.tsv"
analog_path = processed_dir / "analog_fingerprints.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not query_path.exists():
    add_issue("ERROR", "query_fingerprint_available", str(query_path), "Run Calculate Query Fingerprint before this node.")

if not analog_path.exists():
    add_issue("ERROR", "analog_fingerprints_available", str(analog_path), "Run Calculate Analog Fingerprints before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_local_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Local similarity calculation failed before reading inputs.")

query_rows = read_tsv(query_path)
analog_rows = read_tsv(analog_path)
params = load_parameters(params_path)

if len(query_rows) != 1:
    add_issue("ERROR", "one_query_fingerprint_row", str(query_path), f"Expected one query fingerprint row; observed {len(query_rows)}.")

if not analog_rows:
    add_issue("ERROR", "analog_fingerprint_rows_nonempty", str(analog_path), "Analog fingerprint table is empty.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_local_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Local similarity calculation failed after reading inputs.")

query = query_rows[0]
threshold = parse_float(get_param(params, "LOCAL_RDKIT_SIMILARITY_THRESHOLD", "0.55"), 0.55)

query_bitstring = clean(query.get("fingerprint_bitstring"))
if not is_valid_bitstring(query_bitstring):
    add_issue("ERROR", "query_bitstring_valid", clean(query.get("query_id")), "Query fingerprint bitstring is missing or invalid.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_local_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Local similarity calculation failed. See data/processed/analog_local_similarity_issues.csv")

query_bits = bitstring_to_set(query_bitstring)

query_method = clean(query.get("fingerprint_method"))
query_radius = clean(query.get("fingerprint_radius"))
query_n_bits = clean(query.get("fingerprint_n_bits"))
query_chirality = clean(query.get("fingerprint_use_chirality"))

similarity_rows = []

for row in analog_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    analog_bitstring = clean(row.get("fingerprint_bitstring"))

    comparable = True
    status = "calculated"
    message = ""

    if clean(row.get("fingerprint_status")) != "calculated":
        comparable = False
        status = "not_calculated"
        message = "Analog fingerprint was not calculated upstream."
    elif not is_valid_bitstring(analog_bitstring):
        comparable = False
        status = "invalid_bitstring"
        message = "Analog fingerprint bitstring is missing or invalid."
    elif len(analog_bitstring) != len(query_bitstring):
        comparable = False
        status = "fingerprint_length_mismatch"
        message = "Query and analog fingerprint bitstrings have different lengths."
    elif clean(row.get("fingerprint_method")) != query_method:
        comparable = False
        status = "fingerprint_method_mismatch"
        message = "Query and analog fingerprint methods differ."
    elif clean(row.get("fingerprint_radius")) != query_radius:
        comparable = False
        status = "fingerprint_radius_mismatch"
        message = "Query and analog fingerprint radii differ."
    elif clean(row.get("fingerprint_n_bits")) != query_n_bits:
        comparable = False
        status = "fingerprint_size_mismatch"
        message = "Query and analog fingerprint bit counts differ."
    elif clean(row.get("fingerprint_use_chirality")) != query_chirality:
        comparable = False
        status = "fingerprint_chirality_mismatch"
        message = "Query and analog chirality settings differ."

    out = dict(row)
    out.update({
        "node_version_similarity": node_version,
        "query_id": clean(query.get("query_id")),
        "query_name": clean(query.get("query_name")),
        "query_standardized_inchikey": clean(query.get("standardized_inchikey")),
        "query_fingerprint_method": query_method,
        "query_fingerprint_radius": query_radius,
        "query_fingerprint_n_bits": query_n_bits,
        "query_fingerprint_use_chirality": query_chirality,
        "local_similarity_threshold": number_string(threshold),
        "fingerprint_comparable": str(comparable).upper(),
        "similarity_status": status,
        "similarity_message": message,
        "shared_on_bit_count": "",
        "query_on_bit_count": "",
        "analog_on_bit_count": "",
        "union_on_bit_count": "",
        "local_tanimoto_similarity": "",
        "local_dice_similarity": "",
        "local_cosine_similarity": "",
        "local_distance": "",
        "local_similarity_pass": "FALSE",
        "local_similarity_rank": "",
        "possible_query_connectivity_match": str(clean(row.get("is_query_self_match_after_standardization")) == "POSSIBLE_CONNECTIVITY_MATCH").upper(),
    })

    if comparable:
        analog_bits = bitstring_to_set(analog_bitstring)
        scores = similarity_from_bitsets(query_bits, analog_bits)

        out.update({
            "shared_on_bit_count": scores["shared_on_bit_count"],
            "query_on_bit_count": scores["query_on_bit_count"],
            "analog_on_bit_count": scores["analog_on_bit_count"],
            "union_on_bit_count": scores["union_on_bit_count"],
            "local_tanimoto_similarity": number_string(scores["local_tanimoto_similarity"]),
            "local_dice_similarity": number_string(scores["local_dice_similarity"]),
            "local_cosine_similarity": number_string(scores["local_cosine_similarity"]),
            "local_distance": number_string(scores["local_distance"]),
            "local_similarity_pass": str(scores["local_tanimoto_similarity"] >= threshold).upper(),
        })
    else:
        add_issue("WARNING", "fingerprint_comparable", candidate_id, message)

    similarity_rows.append(out)

similarity_rows = sorted(
    similarity_rows,
    key=lambda row: (
        clean(row.get("similarity_status")) != "calculated",
        -(parse_float(row.get("local_tanimoto_similarity"), -1.0) or -1.0),
        clean(row.get("analog_candidate_id")),
    ),
)

rank = 1
for row in similarity_rows:
    if row.get("similarity_status") == "calculated":
        row["local_similarity_rank"] = rank
        rank += 1

passed_rows = [row for row in similarity_rows if row.get("local_similarity_pass") == "TRUE"]
calculated_rows = [row for row in similarity_rows if row.get("similarity_status") == "calculated"]

if not calculated_rows:
    add_issue("ERROR", "local_similarity_scores_available", "analog_local_similarity_scores.tsv", "No local similarity scores were calculated.")
elif not passed_rows:
    add_issue("WARNING", "local_similarity_threshold_pass", "LOCAL_RDKIT_SIMILARITY_THRESHOLD", "No analogs passed the configured local similarity threshold.")

base_fields = list(analog_rows[0].keys()) if analog_rows else []
extra_fields = [
    "node_version_similarity",
    "query_id",
    "query_name",
    "query_standardized_inchikey",
    "query_fingerprint_method",
    "query_fingerprint_radius",
    "query_fingerprint_n_bits",
    "query_fingerprint_use_chirality",
    "local_similarity_threshold",
    "fingerprint_comparable",
    "similarity_status",
    "similarity_message",
    "shared_on_bit_count",
    "query_on_bit_count",
    "analog_on_bit_count",
    "union_on_bit_count",
    "local_tanimoto_similarity",
    "local_dice_similarity",
    "local_cosine_similarity",
    "local_distance",
    "local_similarity_pass",
    "local_similarity_rank",
    "possible_query_connectivity_match",
]
fields = list(dict.fromkeys(base_fields + extra_fields))

write_tsv(processed_dir / "analog_local_similarity_scores.tsv", similarity_rows, fields)
write_tsv(processed_dir / "analog_similarity_threshold_pass.tsv", passed_rows, fields)
write_tsv(cached_dir / "analog_local_similarity_scores.tsv", similarity_rows, fields)
write_tsv(cached_dir / "analog_similarity_threshold_pass.tsv", passed_rows, fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_local_similarity_issues.csv", issues, ["severity", "check_name", "item", "message"])

top_similarity = ""
mean_similarity = ""
if calculated_rows:
    values = [parse_float(row.get("local_tanimoto_similarity"), 0.0) for row in calculated_rows]
    top_similarity = max(values)
    mean_similarity = sum(values) / len(values)

summary = {
    "status": status,
    "node_version": node_version,
    "query_id": clean(query.get("query_id")),
    "query_name": clean(query.get("query_name")),
    "fingerprint_method": query_method,
    "fingerprint_radius": query_radius,
    "fingerprint_n_bits": query_n_bits,
    "fingerprint_use_chirality": query_chirality,
    "input_analogs": len(analog_rows),
    "similarity_scores_calculated": len(calculated_rows),
    "local_similarity_threshold": threshold,
    "analogs_passing_threshold": len(passed_rows),
    "top_tanimoto_similarity": top_similarity,
    "mean_tanimoto_similarity": mean_similarity,
    "possible_query_connectivity_matches": sum(1 for row in similarity_rows if row.get("possible_query_connectivity_match") == "TRUE"),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_local_similarity_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_local_similarity_summary.json", summary)

preview_fields = [
    "local_similarity_rank",
    "analog_candidate_id",
    "analog_pref_name",
    "analog_sources",
    "local_tanimoto_similarity",
    "local_dice_similarity",
    "local_similarity_pass",
    "best_public_similarity_fraction",
    "chembl_activity_record_count",
    "best_standard_potency_nM",
    "best_target_name",
    "possible_query_connectivity_match",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Local analog similarity scores</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Local analog similarity scores</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Top similarity rows</h2>
{table_html(similarity_rows, preview_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_local_similarity_report.html").write_text(html, encoding="utf-8")

print("Local analog similarity calculation complete.")
print("Status:", status)
print("Query:", clean(query.get("query_name")))
print("Input analogs:", len(analog_rows))
print("Similarity scores calculated:", len(calculated_rows))
print("Local similarity threshold:", number_string(threshold))
print("Analogs passing threshold:", len(passed_rows))
print("Top Tanimoto similarity:", number_string(top_similarity))
print("Mean Tanimoto similarity:", number_string(mean_similarity))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_similarity/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Local analog similarity calculation failed. See data/processed/analog_local_similarity_issues.csv")