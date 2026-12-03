#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_analog_properties_and_bioactivities_v1.2"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/chembl")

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


def bool_string(x):
    return "TRUE" if bool(x) else "FALSE"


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


def split_ids(x):
    value = clean(x)
    if is_blank(value):
        return []
    for sep in [";", "|", ","]:
        value = value.replace(sep, " ")
    return [v.strip() for v in value.split() if v.strip()]


def split_filter_values(x):
    value = clean(x)
    if is_blank(value):
        return []
    for sep in [";", "|", ","]:
        value = value.replace(sep, "\n")
    return [v.strip() for v in value.splitlines() if v.strip()]


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def parse_float(x):
    try:
        if is_blank(x):
            return None
        return float(clean(x))
    except Exception:
        return None


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def first_nonblank(*values):
    for value in values:
        if not is_blank(value):
            return clean(value)
    return ""


def load_filters(path):
    filters = {
        "standard_units": [],
        "standard_type": [],
        "standard_relation": [],
        "target_organism": [],
        "assay_type": [],
        "target_confidence_score_min": None,
        "max_activity_rows_per_compound": 25,
    }

    if not Path(path).exists():
        return filters

    for row in read_tsv(path):
        field = clean(row.get("field"))
        value = clean(row.get("value"))

        if field in {"standard_units", "standard_type", "standard_relation", "target_organism", "assay_type"}:
            filters[field] = split_filter_values(value)
        elif field == "target_confidence_score":
            filters["target_confidence_score_min"] = parse_float(value)
        elif field == "max_activity_rows_per_compound":
            parsed = parse_float(value)
            if parsed is not None and parsed > 0:
                filters["max_activity_rows_per_compound"] = int(parsed)

    return filters


def build_url(resource, params):
    query = urllib.parse.urlencode(params, safe=",")
    return f"https://www.ebi.ac.uk/chembl/api/data/{resource}.json?{query}"


def fetch_json(url, timeout=45):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "compound-similarity-analog-discovery-workflow/1.0",
            "Accept": "application/json",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_collection(resource, record_key, params, max_pages=30):
    rows = []
    audit = []
    url = build_url(resource, params)
    pages = 0

    while url and pages < max_pages:
        pages += 1
        try:
            data = fetch_json(url)
            page_rows = data.get(record_key, [])
            rows.extend(page_rows)

            audit.append({
                "resource": resource,
                "url": url,
                "fetch_status": "success",
                "rows_returned": len(page_rows),
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": "",
            })

            next_url = data.get("page_meta", {}).get("next")
            if next_url:
                url = next_url if next_url.startswith("http") else urllib.parse.urljoin("https://www.ebi.ac.uk", next_url)
            else:
                url = ""

            time.sleep(0.05)

        except Exception as exc:
            audit.append({
                "resource": resource,
                "url": url,
                "fetch_status": "failed",
                "rows_returned": 0,
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": str(exc),
            })
            break

    if url and pages >= max_pages:
        audit.append({
            "resource": resource,
            "url": url,
            "fetch_status": "page_limit_reached",
            "rows_returned": 0,
            "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "message": f"Stopped after {max_pages} pages.",
        })

    return rows, audit


def chunks(values, size):
    for i in range(0, len(values), size):
        yield values[i:i + size]


def normalize_potency_nm(value, units):
    parsed = parse_float(value)
    if parsed is None or parsed <= 0:
        return None

    unit = clean(units).lower()
    if unit == "nm":
        return parsed
    if unit in {"um", "µm", "μm"}:
        return parsed * 1000
    if unit == "pm":
        return parsed * 0.001
    return None


def activity_passes_nonconfidence_filters(row, filters):
    if filters["standard_type"] and clean(row.get("standard_type")) not in filters["standard_type"]:
        return False
    if filters["standard_units"] and clean(row.get("standard_units")) not in filters["standard_units"]:
        return False
    if filters["standard_relation"] and clean(row.get("standard_relation")) not in filters["standard_relation"]:
        return False
    if filters["target_organism"] and clean(row.get("target_organism")) not in filters["target_organism"]:
        return False
    if filters["assay_type"] and clean(row.get("assay_type")) not in filters["assay_type"]:
        return False
    return True


def activity_passes_filters(row, filters):
    if not activity_passes_nonconfidence_filters(row, filters):
        return False

    min_conf = filters["target_confidence_score_min"]
    if min_conf is not None:
        conf = parse_float(row.get("target_confidence_score"))
        if conf is None or conf < min_conf:
            return False

    return True


def activity_quality_tier(row, filters):
    if activity_passes_filters(row, filters):
        return "preferred"

    if not is_blank(row.get("standard_value_nM")):
        if activity_passes_nonconfidence_filters(row, filters) and is_blank(row.get("target_confidence_score")):
            return "standardized_potency_confidence_missing"
        if activity_passes_nonconfidence_filters(row, filters):
            return "standardized_potency_lower_confidence"
        return "standardized_potency_other_context"

    if not is_blank(row.get("standard_type")) or not is_blank(row.get("activity_comment")):
        return "annotation_only"

    return "low_information"


analog_path = processed_dir / "standardized_analog_structures.tsv"
filters_path = processed_dir / "bioactivity_filters_validated.tsv"

if not analog_path.exists():
    add_issue("ERROR", "standardized_analog_structures_available", str(analog_path), "Run Resolve and Standardize Analog Structures before this node.")

if not filters_path.exists():
    add_issue("ERROR", "bioactivity_filters_available", str(filters_path), "Run Validate Query Compound Input before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_bioactivity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog bioactivity retrieval failed before reading inputs.")

analog_rows = read_tsv(analog_path)
filters = load_filters(filters_path)

chembl_to_candidates = {}
candidate_to_chembl = {}

for row in analog_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    chembl_ids = unique_preserve(
        [
            x.upper()
            for x in split_ids(row.get("primary_chembl_id")) + split_ids(row.get("analog_chembl_ids"))
            if x.upper().startswith("CHEMBL")
        ]
    )
    candidate_to_chembl[candidate_id] = chembl_ids
    for chembl_id in chembl_ids:
        chembl_to_candidates.setdefault(chembl_id, []).append(candidate_id)

all_chembl_ids = sorted(chembl_to_candidates.keys())

molecule_rows_raw = []
mechanism_rows_raw = []
activity_rows_raw = []
assay_rows_raw = []
fetch_audit = []

for chembl_chunk in chunks(all_chembl_ids, 20):
    id_string = ",".join(chembl_chunk)

    mol_rows, audit = fetch_collection(
        "molecule",
        "molecules",
        {"molecule_chembl_id__in": id_string, "limit": 1000},
    )
    molecule_rows_raw.extend(mol_rows)
    fetch_audit.extend(audit)

    mech_rows, audit = fetch_collection(
        "mechanism",
        "mechanisms",
        {"molecule_chembl_id__in": id_string, "limit": 1000},
    )
    mechanism_rows_raw.extend(mech_rows)
    fetch_audit.extend(audit)

    act_rows, audit = fetch_collection(
        "activity",
        "activities",
        {"molecule_chembl_id__in": id_string, "limit": 1000},
        max_pages=25,
    )
    activity_rows_raw.extend(act_rows)
    fetch_audit.extend(audit)

assay_ids = sorted(unique_preserve([activity.get("assay_chembl_id") for activity in activity_rows_raw]))

for assay_chunk in chunks(assay_ids, 20):
    id_string = ",".join(assay_chunk)
    rows, audit = fetch_collection(
        "assay",
        "assays",
        {"assay_chembl_id__in": id_string, "limit": 1000},
        max_pages=20,
    )
    assay_rows_raw.extend(rows)
    fetch_audit.extend(audit)

molecule_by_id = {}
for mol in molecule_rows_raw:
    chembl_id = clean(mol.get("molecule_chembl_id")).upper()
    if chembl_id:
        molecule_by_id[chembl_id] = mol

assay_by_id = {}
for assay in assay_rows_raw:
    assay_id = clean(assay.get("assay_chembl_id"))
    if assay_id:
        assay_by_id[assay_id] = assay

mechanism_by_id = {}
for mech in mechanism_rows_raw:
    chembl_id = clean(mech.get("molecule_chembl_id")).upper()
    if chembl_id:
        mechanism_by_id.setdefault(chembl_id, []).append(mech)

activity_rows_all = []
seen_activity_keys = set()

for activity in activity_rows_raw:
    chembl_id = clean(activity.get("molecule_chembl_id")).upper()
    candidate_ids = chembl_to_candidates.get(chembl_id, [])
    assay_id = clean(activity.get("assay_chembl_id"))
    assay = assay_by_id.get(assay_id, {})
    potency_nm = normalize_potency_nm(activity.get("standard_value"), activity.get("standard_units"))

    activity_confidence = clean(activity.get("target_confidence_score"))
    assay_confidence = clean(assay.get("confidence_score"))
    effective_confidence = first_nonblank(activity_confidence, assay_confidence)
    confidence_source = ""
    if not is_blank(activity_confidence):
        confidence_source = "activity.target_confidence_score"
    elif not is_blank(assay_confidence):
        confidence_source = "assay.confidence_score"

    for candidate_id in candidate_ids:
        key = "|".join([
            candidate_id,
            clean(activity.get("activity_id")),
            chembl_id,
            assay_id,
            clean(activity.get("target_chembl_id")),
            clean(activity.get("standard_type")),
            clean(activity.get("standard_value")),
        ])
        if key in seen_activity_keys:
            continue
        seen_activity_keys.add(key)

        out = {
            "analog_candidate_id": candidate_id,
            "molecule_chembl_id": chembl_id,
            "activity_id": clean(activity.get("activity_id")),
            "assay_chembl_id": assay_id,
            "assay_type": first_nonblank(activity.get("assay_type"), assay.get("assay_type")),
            "assay_description": first_nonblank(activity.get("assay_description"), assay.get("description")),
            "assay_category": clean(assay.get("assay_category")),
            "bao_format": clean(assay.get("bao_format")),
            "assay_organism": clean(assay.get("assay_organism")),
            "assay_tax_id": clean(assay.get("assay_tax_id")),
            "assay_tissue": clean(assay.get("assay_tissue")),
            "assay_cell_type": clean(assay.get("assay_cell_type")),
            "assay_subcellular_fraction": clean(assay.get("assay_subcellular_fraction")),
            "assay_confidence_score": assay_confidence,
            "assay_confidence_description": clean(assay.get("confidence_description")),
            "target_chembl_id": first_nonblank(activity.get("target_chembl_id"), assay.get("target_chembl_id")),
            "target_pref_name": clean(activity.get("target_pref_name")),
            "target_organism": first_nonblank(activity.get("target_organism"), assay.get("assay_organism")),
            "target_confidence_score": effective_confidence,
            "target_confidence_score_source": confidence_source,
            "standard_type": clean(activity.get("standard_type")),
            "standard_relation": clean(activity.get("standard_relation")),
            "standard_value": clean(activity.get("standard_value")),
            "standard_units": clean(activity.get("standard_units")),
            "standard_value_nM": number_string(potency_nm),
            "pchembl_value": clean(activity.get("pchembl_value")),
            "activity_comment": clean(activity.get("activity_comment")),
            "data_validity_comment": clean(activity.get("data_validity_comment")),
            "document_chembl_id": clean(activity.get("document_chembl_id")),
            "src_id": clean(activity.get("src_id")),
        }

        out["passes_preferred_filters"] = bool_string(activity_passes_filters(out, filters))
        out["activity_quality_tier"] = activity_quality_tier(out, filters)
        activity_rows_all.append(out)


def activity_sort_key(row):
    tier_order = {
        "preferred": 0,
        "standardized_potency_lower_confidence": 1,
        "standardized_potency_confidence_missing": 2,
        "standardized_potency_other_context": 3,
        "annotation_only": 4,
        "low_information": 5,
    }
    pchembl = parse_float(row.get("pchembl_value"))
    potency = parse_float(row.get("standard_value_nM"))
    confidence = parse_float(row.get("target_confidence_score"))
    return (
        tier_order.get(row.get("activity_quality_tier"), 9),
        -(confidence if confidence is not None else -1),
        -(pchembl if pchembl is not None else -1),
        potency if potency is not None else 1e99,
    )


activity_rows_all = sorted(activity_rows_all, key=activity_sort_key)

max_per_compound = filters["max_activity_rows_per_compound"]
kept_activity_rows = []
counts_by_candidate = {}

for row in activity_rows_all:
    candidate_id = row["analog_candidate_id"]
    count = counts_by_candidate.get(candidate_id, 0)
    if count < max_per_compound:
        kept_activity_rows.append(row)
        counts_by_candidate[candidate_id] = count + 1

activities_by_candidate = {}
for row in kept_activity_rows:
    activities_by_candidate.setdefault(row["analog_candidate_id"], []).append(row)

mechanism_rows = []
for chembl_id, mechanisms in mechanism_by_id.items():
    for mech in mechanisms:
        for candidate_id in chembl_to_candidates.get(chembl_id, []):
            mechanism_rows.append({
                "analog_candidate_id": candidate_id,
                "molecule_chembl_id": chembl_id,
                "mechanism_of_action": clean(mech.get("mechanism_of_action")),
                "action_type": clean(mech.get("action_type")),
                "target_chembl_id": clean(mech.get("target_chembl_id")),
                "target_name": clean(mech.get("target_name")),
                "mechanism_comment": clean(mech.get("mechanism_comment")),
                "max_phase": clean(mech.get("max_phase")),
            })

mechanisms_by_candidate = {}
for row in mechanism_rows:
    mechanisms_by_candidate.setdefault(row["analog_candidate_id"], []).append(row)

summary_fields = [
    "analog_candidate_id", "analog_pref_name", "primary_chembl_id", "analog_chembl_ids",
    "primary_pubchem_cid", "analog_pubchem_cids", "has_chembl_id",
    "chembl_molecule_records_found", "chembl_activity_record_count",
    "preferred_activity_record_count", "standardized_potency_activity_count",
    "confidence_metadata_missing_activity_count", "chembl_mechanism_record_count",
    "best_standard_potency_nM", "best_pchembl_value", "best_activity_type",
    "best_activity_relation", "best_target_chembl_id", "best_target_name",
    "best_assay_type", "best_assay_confidence_score", "best_assay_confidence_description",
    "human_activity_record_count", "binding_activity_count", "functional_activity_count",
    "high_confidence_target_activity_count", "unique_activity_targets",
    "activity_target_names", "mechanism_summary", "max_clinical_phase",
    "therapeutic_flag", "molecule_type", "black_box_warning",
    "property_completeness_fraction", "bioactivity_annotation_status",
]

summary_rows = []

for row in analog_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    chembl_ids = candidate_to_chembl.get(candidate_id, [])
    molecules = [molecule_by_id[x] for x in chembl_ids if x in molecule_by_id]
    acts = activities_by_candidate.get(candidate_id, [])
    mechs = mechanisms_by_candidate.get(candidate_id, [])
    best_activity = acts[0] if acts else {}

    max_phase_values = []
    for mol in molecules:
        parsed = parse_float(mol.get("max_phase"))
        if parsed is not None:
            max_phase_values.append(parsed)
    for mech in mechs:
        parsed = parse_float(mech.get("max_phase"))
        if parsed is not None:
            max_phase_values.append(parsed)
    parsed_existing = parse_float(row.get("analog_max_phase"))
    if parsed_existing is not None:
        max_phase_values.append(parsed_existing)

    property_fields = ["molecular_weight", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds", "heavy_atom_count", "qed"]
    property_complete = sum(1 for field in property_fields if not is_blank(row.get(field)))
    property_fraction = property_complete / len(property_fields)

    target_names = unique_preserve([a.get("target_pref_name") for a in acts if not is_blank(a.get("target_pref_name"))])
    mechanism_text = unique_preserve([
        "; ".join([x for x in [m.get("mechanism_of_action"), m.get("action_type"), m.get("target_name")] if not is_blank(x)])
        for m in mechs
    ])

    summary_rows.append({
        "analog_candidate_id": candidate_id,
        "analog_pref_name": clean(row.get("analog_pref_name")),
        "primary_chembl_id": clean(row.get("primary_chembl_id")),
        "analog_chembl_ids": ";".join(chembl_ids),
        "primary_pubchem_cid": clean(row.get("primary_pubchem_cid")),
        "analog_pubchem_cids": clean(row.get("analog_pubchem_cids")),
        "has_chembl_id": bool_string(len(chembl_ids) > 0),
        "chembl_molecule_records_found": len(molecules),
        "chembl_activity_record_count": len(acts),
        "preferred_activity_record_count": sum(1 for a in acts if a.get("passes_preferred_filters") == "TRUE"),
        "standardized_potency_activity_count": sum(1 for a in acts if not is_blank(a.get("standard_value_nM"))),
        "confidence_metadata_missing_activity_count": sum(1 for a in acts if is_blank(a.get("target_confidence_score"))),
        "chembl_mechanism_record_count": len(mechs),
        "best_standard_potency_nM": clean(best_activity.get("standard_value_nM")),
        "best_pchembl_value": clean(best_activity.get("pchembl_value")),
        "best_activity_type": clean(best_activity.get("standard_type")),
        "best_activity_relation": clean(best_activity.get("standard_relation")),
        "best_target_chembl_id": clean(best_activity.get("target_chembl_id")),
        "best_target_name": clean(best_activity.get("target_pref_name")),
        "best_assay_type": clean(best_activity.get("assay_type")),
        "best_assay_confidence_score": clean(best_activity.get("assay_confidence_score")),
        "best_assay_confidence_description": clean(best_activity.get("assay_confidence_description")),
        "human_activity_record_count": sum(1 for a in acts if a.get("target_organism") == "Homo sapiens"),
        "binding_activity_count": sum(1 for a in acts if a.get("assay_type") == "B"),
        "functional_activity_count": sum(1 for a in acts if a.get("assay_type") == "F"),
        "high_confidence_target_activity_count": sum(1 for a in acts if (parse_float(a.get("target_confidence_score")) or 0) >= 8),
        "unique_activity_targets": len(target_names),
        "activity_target_names": "; ".join(target_names[:20]),
        "mechanism_summary": " | ".join(mechanism_text[:10]),
        "max_clinical_phase": number_string(max(max_phase_values), digits=0) if max_phase_values else "",
        "therapeutic_flag": clean(row.get("analog_therapeutic_flag")),
        "molecule_type": clean(row.get("analog_molecule_type")),
        "black_box_warning": clean(row.get("analog_black_box_warning")),
        "property_completeness_fraction": number_string(property_fraction),
        "bioactivity_annotation_status": "activity_found" if acts else ("chembl_id_without_activity" if chembl_ids else "no_chembl_id"),
    })

summary_by_candidate = {row["analog_candidate_id"]: row for row in summary_rows}
merged_rows = []

for row in analog_rows:
    out = dict(row)
    out.update(summary_by_candidate.get(clean(row.get("analog_candidate_id")), {}))
    merged_rows.append(out)

assay_fields = [
    "assay_chembl_id", "assay_type", "assay_category", "description",
    "bao_format", "assay_organism", "assay_tax_id", "assay_tissue",
    "assay_cell_type", "assay_subcellular_fraction", "confidence_score",
    "confidence_description", "target_chembl_id",
]

assay_rows = []
for assay in assay_rows_raw:
    assay_rows.append({field: clean(assay.get(field)) for field in assay_fields})

activity_fields = [
    "analog_candidate_id", "molecule_chembl_id", "activity_id", "assay_chembl_id",
    "assay_type", "assay_description", "assay_category", "bao_format",
    "assay_organism", "assay_tax_id", "assay_tissue", "assay_cell_type",
    "assay_subcellular_fraction", "assay_confidence_score",
    "assay_confidence_description", "target_chembl_id", "target_pref_name",
    "target_organism", "target_confidence_score", "target_confidence_score_source",
    "standard_type", "standard_relation", "standard_value", "standard_units",
    "standard_value_nM", "pchembl_value", "activity_comment",
    "data_validity_comment", "document_chembl_id", "src_id",
    "passes_preferred_filters", "activity_quality_tier",
]

mechanism_fields = [
    "analog_candidate_id", "molecule_chembl_id", "mechanism_of_action", "action_type",
    "target_chembl_id", "target_name", "mechanism_comment", "max_phase",
]

merged_fields = list(dict.fromkeys((list(analog_rows[0].keys()) if analog_rows else []) + summary_fields))
fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "chembl_analog_assays.tsv", assay_rows, assay_fields)
write_tsv(processed_dir / "chembl_analog_activity_all.tsv", activity_rows_all, activity_fields)
write_tsv(processed_dir / "chembl_analog_activity_retrieved.tsv", kept_activity_rows, activity_fields)
write_tsv(processed_dir / "chembl_analog_mechanisms.tsv", mechanism_rows, mechanism_fields)
write_tsv(processed_dir / "analog_bioactivity_summary.tsv", summary_rows, summary_fields)
write_tsv(processed_dir / "analog_properties_and_bioactivities.tsv", merged_rows, merged_fields)
write_tsv(processed_dir / "analog_bioactivity_fetch_audit.tsv", fetch_audit, fetch_fields)

write_tsv(cached_dir / "chembl_analog_assays.tsv", assay_rows, assay_fields)
write_tsv(cached_dir / "chembl_analog_activity_all.tsv", activity_rows_all, activity_fields)
write_tsv(cached_dir / "chembl_analog_activity_retrieved.tsv", kept_activity_rows, activity_fields)
write_tsv(cached_dir / "chembl_analog_mechanisms.tsv", mechanism_rows, mechanism_fields)
write_tsv(cached_dir / "analog_properties_and_bioactivities.tsv", merged_rows, merged_fields)

if all_chembl_ids and not activity_rows_all:
    add_issue("WARNING", "chembl_activity_available", "activity_endpoint", "No ChEMBL activity rows were returned for analogs with ChEMBL IDs.")

if assay_ids and not assay_rows:
    add_issue("WARNING", "chembl_assay_metadata_available", "assay_endpoint", "No ChEMBL assay metadata was returned; preferred activity confidence cannot be evaluated.")

if activity_rows_all and not any(row.get("passes_preferred_filters") == "TRUE" for row in kept_activity_rows):
    add_issue(
        "WARNING",
        "preferred_activity_filter_result",
        "chembl_activity",
        "Activity rows were retrieved, but none passed all preferred filters. Check assay confidence metadata and filter thresholds.",
    )

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "chembl_fetch_complete", "chembl_api", "One or more ChEMBL fetch requests failed or hit the page limit; see analog_bioactivity_fetch_audit.tsv.")

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_bioactivity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "standardized_analogs": len(analog_rows),
    "analogs_with_chembl_id": sum(1 for row in summary_rows if row["has_chembl_id"] == "TRUE"),
    "chembl_ids_queried": len(all_chembl_ids),
    "assay_ids_queried": len(assay_ids),
    "assay_rows_retrieved": len(assay_rows),
    "raw_activity_rows": len(activity_rows_all),
    "activity_rows_retained": len(kept_activity_rows),
    "analogs_with_activity": sum(1 for row in summary_rows if int(row["chembl_activity_record_count"]) > 0),
    "analogs_with_preferred_activity": sum(1 for row in summary_rows if int(row["preferred_activity_record_count"]) > 0),
    "activity_rows_with_confidence_metadata": sum(1 for row in kept_activity_rows if not is_blank(row.get("target_confidence_score"))),
    "activity_rows_missing_confidence_metadata": sum(1 for row in kept_activity_rows if is_blank(row.get("target_confidence_score"))),
    "mechanism_rows": len(mechanism_rows),
    "max_activity_rows_per_compound": max_per_compound,
    "warnings": warning_count,
    "errors": error_count,
}

summary_table = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_bioactivity_retrieval_summary.tsv", summary_table, ["metric", "value"])
write_json(processed_dir / "analog_bioactivity_retrieval_summary.json", summary)

preview_fields = [
    "analog_candidate_id", "analog_pref_name", "has_chembl_id",
    "chembl_activity_record_count", "preferred_activity_record_count",
    "standardized_potency_activity_count", "confidence_metadata_missing_activity_count",
    "best_standard_potency_nM", "best_pchembl_value", "best_target_name",
    "best_assay_confidence_score", "max_clinical_phase", "bioactivity_annotation_status",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Analog properties and bioactivities</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Analog properties and bioactivities</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_table, ["metric", "value"])}
<h2>Analog bioactivity preview</h2>
{table_html(summary_rows, preview_fields, max_rows=120)}
<h2>Retrieved activity preview</h2>
{table_html(kept_activity_rows, activity_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_properties_and_bioactivities_report.html").write_text(html, encoding="utf-8")

print("Analog property and bioactivity retrieval complete.")
print("Status:", status)
print("Standardized analogs:", len(analog_rows))
print("Analogs with ChEMBL ID:", summary["analogs_with_chembl_id"])
print("ChEMBL IDs queried:", len(all_chembl_ids))
print("Assay IDs queried:", len(assay_ids))
print("Assay rows retrieved:", len(assay_rows))
print("Raw activity rows:", len(activity_rows_all))
print("Activity rows retained:", len(kept_activity_rows))
print("Analogs with activity:", summary["analogs_with_activity"])
print("Analogs with preferred activity:", summary["analogs_with_preferred_activity"])
print("Activity rows with confidence metadata:", summary["activity_rows_with_confidence_metadata"])
print("Mechanism rows:", len(mechanism_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog property and bioactivity retrieval failed. See data/processed/analog_bioactivity_retrieval_issues.csv")