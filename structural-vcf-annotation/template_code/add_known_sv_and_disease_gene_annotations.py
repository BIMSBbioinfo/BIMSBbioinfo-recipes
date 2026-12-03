#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path


OUTDIR = Path("add_known_sv_and_disease_gene_annotations")
OUTDIR.mkdir(parents=True, exist_ok=True)

SV_INPUT = Path("annotate_sv_genomic_context/annotated_structural_variants.tsv")
KNOWN_SV_INPUT = Path("check_structural_annotation_resources/known_structural_variants.tsv")
DISEASE_GENE_INPUT = Path("check_structural_annotation_resources/disease_genes.tsv")

ANNOTATED_OUT = OUTDIR / "known_disease_annotated_structural_variants.tsv"
KNOWN_MATCHES_OUT = OUTDIR / "known_sv_matches.tsv"
DISEASE_MATCHES_OUT = OUTDIR / "disease_gene_matches.tsv"
SUMMARY_OUT = OUTDIR / "known_disease_annotation_summary.tsv"
CLINICAL_SUMMARY_OUT = OUTDIR / "clinical_class_summary.tsv"
DISEASE_CATEGORY_SUMMARY_OUT = OUTDIR / "disease_gene_category_summary.tsv"
ISSUES_OUT = OUTDIR / "known_disease_annotation_issues.csv"
MANIFEST_OUT = OUTDIR / "known_disease_annotation_manifest.json"
REPORT_OUT = OUTDIR / "report.html"


issues = []


def add_issue(severity, source, item, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "item": str(item),
        "issue": issue
    })


def read_tsv(path, required=None):
    if not path.exists():
        raise SystemExit(f"Required input file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []

        if required:
            missing = [field for field in required if field not in fieldnames]
            if missing:
                raise SystemExit(
                    f"{path} missing required columns: {', '.join(missing)}"
                )

        rows = []
        for row in reader:
            clean = {
                (key or "").strip(): (value or "").strip()
                for key, value in row.items()
                if key is not None
            }
            if any(value for value in clean.values()):
                rows.append(clean)

    return fieldnames, rows


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def first_value(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in (None, ""):
            return str(value).strip()
    return default


def as_int(value, default=None):
    if value is None:
        return default
    text = str(value).strip()
    if text == "" or text.upper() in {"NA", "NAN", "."}:
        return default
    try:
        return int(float(text))
    except ValueError:
        return default


def as_float(value, default=None):
    if value is None:
        return default
    text = str(value).strip()
    if text == "" or text.upper() in {"NA", "NAN", "."}:
        return default
    text = text.replace(",", ".")
    is_percent = text.endswith("%")
    text = text.rstrip("%").lstrip("<>").strip()
    try:
        number = float(text)
        if is_percent:
            number = number / 100.0
        return number
    except ValueError:
        return default


def split_values(value):
    if value is None:
        return []
    text = str(value).strip()
    if text == "" or text in {".", "NA", "None", "none"}:
        return []

    for sep in ["|", ","]:
        text = text.replace(sep, ";")

    values = []
    for item in text.split(";"):
        item = item.strip()
        if item and item not in {".", "NA", "None", "none"}:
            values.append(item)

    return list(dict.fromkeys(values))


def unique_join(values):
    clean = []
    for value in values:
        if value is None:
            continue
        text = str(value).strip()
        if text and text not in {".", "NA", "None", "none"}:
            clean.append(text)
    return ";".join(dict.fromkeys(clean))


def normalize_key(value):
    return str(value or "").strip().upper()


def interval_from_row(row):
    chrom = first_value(row, ["chrom", "#CHROM", "chr"])
    start = as_int(first_value(row, ["start", "pos", "position"]))
    end = as_int(first_value(row, ["end", "stop"]))

    if start is None:
        return chrom, None, None

    if end is None:
        end = start

    if end < start:
        start, end = end, start

    return chrom, start, end


def overlap_bp(a_start, a_end, b_start, b_end):
    if None in (a_start, a_end, b_start, b_end):
        return 0
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def interval_len(start, end):
    if start is None or end is None:
        return 0
    return max(1, end - start + 1)


def variant_gene_entries(row):
    entries = []

    for role, id_col, name_col in [
        ("overlap", "overlapping_gene_ids", "overlapping_genes"),
        ("breakpoint", "breakpoint_gene_ids", "breakpoint_genes"),
    ]:
        gene_ids = split_values(row.get(id_col, ""))
        gene_names = split_values(row.get(name_col, ""))

        for gene_id, gene_name in zip_longest(gene_ids, gene_names, fillvalue=""):
            gene_id = str(gene_id or "").strip()
            gene_name = str(gene_name or "").strip()
            if gene_id or gene_name:
                entries.append({
                    "role": role,
                    "gene_id": gene_id,
                    "gene_name": gene_name
                })

    nearest_gene_id = row.get("nearest_gene_id", "").strip()
    nearest_gene_name = row.get("nearest_gene_name", "").strip()
    if nearest_gene_id or nearest_gene_name:
        entries.append({
            "role": "nearest",
            "gene_id": nearest_gene_id,
            "gene_name": nearest_gene_name
        })

    seen = set()
    clean = []
    for entry in entries:
        key = (
            entry["role"],
            normalize_key(entry["gene_id"]),
            normalize_key(entry["gene_name"])
        )
        if key not in seen:
            seen.add(key)
            clean.append(entry)

    return clean


def variant_gene_set(row):
    genes = set()
    for entry in variant_gene_entries(row):
        if entry["gene_name"]:
            genes.add(normalize_key(entry["gene_name"]))
        if entry["gene_id"]:
            genes.add(normalize_key(entry["gene_id"]))
    return genes


def known_gene_set(row):
    genes = set()
    for value in split_values(first_value(row, ["genes", "gene", "gene_name", "gene_id"])):
        genes.add(normalize_key(value))
    return genes


def svtype_compatible(variant_row, known_row):
    v_type = normalize_key(first_value(variant_row, ["svtype", "SVTYPE"]))
    k_type = normalize_key(first_value(known_row, ["svtype", "SVTYPE"]))

    if v_type and k_type and v_type == k_type:
        return True

    v_class = normalize_key(first_value(variant_row, ["sv_class", "class"]))
    k_class = normalize_key(first_value(known_row, ["sv_class", "class"]))

    if v_class and k_class and v_class == k_class:
        return True

    return False


def match_known_sv(variant_row, known_row):
    if not svtype_compatible(variant_row, known_row):
        return None

    v_chrom, v_start, v_end = interval_from_row(variant_row)
    k_chrom, k_start, k_end = interval_from_row(known_row)

    v_type = normalize_key(first_value(variant_row, ["svtype", "SVTYPE"]))
    is_breakend = (
        v_type in {"BND", "TRA"}
        or first_value(variant_row, ["is_breakend"]).lower() in {"true", "yes", "1"}
    )

    v_genes = variant_gene_set(variant_row)
    k_genes = known_gene_set(known_row)
    shared_genes = sorted(v_genes & k_genes)

    if is_breakend:
        breakpoint_distance = ""
        if v_chrom and k_chrom and v_chrom == k_chrom and v_start is not None and k_start is not None:
            breakpoint_distance = abs(v_start - k_start)

        if breakpoint_distance != "" and breakpoint_distance <= 1000:
            match_type = "breakpoint_proximity"
        elif shared_genes:
            match_type = "shared_gene_context"
        else:
            return None

        return {
            "match_type": match_type,
            "coordinate_overlap_bp": "",
            "variant_reciprocal_overlap": "",
            "known_reciprocal_overlap": "",
            "breakpoint_distance_bp": breakpoint_distance,
            "shared_genes": ";".join(shared_genes)
        }

    if not v_chrom or not k_chrom or v_chrom != k_chrom:
        return None

    if None in (v_start, v_end, k_start, k_end):
        return None

    ov = overlap_bp(v_start, v_end, k_start, k_end)
    v_len = interval_len(v_start, v_end)
    k_len = interval_len(k_start, k_end)
    v_recip = ov / v_len if v_len else 0
    k_recip = ov / k_len if k_len else 0
    start_distance = abs(v_start - k_start)
    end_distance = abs(v_end - k_end)
    breakpoint_distance = max(start_distance, end_distance)

    if v_type == "INS":
        if start_distance <= 100:
            match_type = "insertion_breakpoint_proximity"
        elif shared_genes:
            match_type = "shared_gene_context"
        else:
            return None
    elif v_recip >= 0.5 and k_recip >= 0.5:
        match_type = "reciprocal_interval_overlap"
    elif ov > 0 and (v_recip >= 0.2 or k_recip >= 0.2) and shared_genes:
        match_type = "partial_interval_overlap_with_shared_gene"
    elif breakpoint_distance <= 1000:
        match_type = "breakpoint_proximity"
    else:
        return None

    return {
        "match_type": match_type,
        "coordinate_overlap_bp": ov,
        "variant_reciprocal_overlap": round(v_recip, 4),
        "known_reciprocal_overlap": round(k_recip, 4),
        "breakpoint_distance_bp": breakpoint_distance,
        "shared_genes": ";".join(shared_genes)
    }


def disease_gene_indexes(rows):
    by_gene = defaultdict(list)
    by_gene_id = defaultdict(list)

    for row in rows:
        gene = first_value(row, ["gene", "gene_name", "symbol"])
        gene_id = first_value(row, ["gene_id", "ensembl_gene_id"])

        if gene:
            by_gene[normalize_key(gene)].append(row)
        if gene_id:
            by_gene_id[normalize_key(gene_id)].append(row)

    return by_gene, by_gene_id


def disease_matches_for_variant(variant_row, by_gene, by_gene_id):
    matches = []
    seen = set()

    for entry in variant_gene_entries(variant_row):
        candidate_rows = []
        gene_name_key = normalize_key(entry["gene_name"])
        gene_id_key = normalize_key(entry["gene_id"])

        if gene_name_key in by_gene:
            candidate_rows.extend(by_gene[gene_name_key])
        if gene_id_key in by_gene_id:
            candidate_rows.extend(by_gene_id[gene_id_key])

        for disease_row in candidate_rows:
            disease_gene = first_value(disease_row, ["gene", "gene_name", "symbol"])
            disease_gene_id = first_value(disease_row, ["gene_id", "ensembl_gene_id"])

            key = (
                first_value(variant_row, ["variant_id", "original_id"]),
                entry["role"],
                normalize_key(disease_gene),
                normalize_key(disease_gene_id),
                first_value(disease_row, ["category"]),
                first_value(disease_row, ["disease_area"])
            )

            if key in seen:
                continue

            seen.add(key)
            matches.append({
                "variant_id": first_value(variant_row, ["variant_id", "original_id"]),
                "original_id": first_value(variant_row, ["original_id", "variant_id"]),
                "gene": disease_gene,
                "gene_id": disease_gene_id,
                "gene_role": entry["role"],
                "category": first_value(disease_row, ["category"]),
                "inheritance_or_context": first_value(disease_row, ["inheritance_or_context", "inheritance"]),
                "disease_area": first_value(disease_row, ["disease_area", "disease"]),
                "evidence_level": first_value(disease_row, ["evidence_level", "evidence"]),
                "present_in_gene_annotation": first_value(disease_row, ["present_in_gene_annotation"]),
                "notes": first_value(disease_row, ["notes"])
            })

    return matches


def clinical_context(known_matches, disease_matches):
    classes = [normalize_key(row.get("clinical_class")) for row in known_matches]
    disease_roles = {row.get("gene_role", "") for row in disease_matches}

    if any("PATHOGENIC" in value and "BENIGN" not in value for value in classes):
        return "known_pathogenic_structural_variant"
    if any("LIKELY_PATHOGENIC" in value for value in classes):
        return "known_likely_pathogenic_structural_variant"
    if disease_matches and ({"overlap", "breakpoint"} & disease_roles):
        return "disease_gene_structural_variant"
    if known_matches:
        return "known_structural_variant"
    if disease_matches:
        return "near_disease_gene"
    return "no_known_disease_annotation"


def evidence_summary(known_matches, disease_matches):
    parts = []

    if known_matches:
        parts.append(f"{len(known_matches)} known SV match(es)")

    if disease_matches:
        genes = unique_join(row.get("gene") for row in disease_matches)
        parts.append(f"{len(disease_matches)} disease-gene annotation(s): {genes}")

    if not parts:
        return "No known SV or disease-gene annotation"

    return "; ".join(parts)


sv_fields, sv_rows = read_tsv(
    SV_INPUT,
    required=["variant_id", "chrom", "start", "end", "svtype"]
)

known_fields, known_rows = read_tsv(KNOWN_SV_INPUT)
disease_fields, disease_rows = read_tsv(DISEASE_GENE_INPUT)

if not sv_rows:
    raise SystemExit("No structural variants found to annotate.")

if not known_rows:
    add_issue("WARNING", "KNOWN_SV_TABLE", KNOWN_SV_INPUT, "Known SV table is empty.")

if not disease_rows:
    add_issue("WARNING", "DISEASE_GENE_TABLE", DISEASE_GENE_INPUT, "Disease gene table is empty.")

disease_by_gene, disease_by_gene_id = disease_gene_indexes(disease_rows)

known_match_rows = []
disease_match_rows = []
output_rows = []

for variant in sv_rows:
    variant_id = first_value(variant, ["variant_id", "original_id"])

    variant_known_matches = []
    for known in known_rows:
        match = match_known_sv(variant, known)
        if not match:
            continue

        known_match = {
            "variant_id": variant_id,
            "original_id": first_value(variant, ["original_id", "variant_id"]),
            "known_variant_id": first_value(known, ["variant_id", "known_variant_id", "id"]),
            "match_type": match["match_type"],
            "coordinate_overlap_bp": match["coordinate_overlap_bp"],
            "variant_reciprocal_overlap": match["variant_reciprocal_overlap"],
            "known_reciprocal_overlap": match["known_reciprocal_overlap"],
            "breakpoint_distance_bp": match["breakpoint_distance_bp"],
            "shared_genes": match["shared_genes"],
            "known_svtype": first_value(known, ["svtype", "SVTYPE"]),
            "known_sv_class": first_value(known, ["sv_class", "class"]),
            "known_chrom": first_value(known, ["chrom", "#CHROM", "chr"]),
            "known_start": first_value(known, ["start", "pos", "position"]),
            "known_end": first_value(known, ["end", "stop"]),
            "known_genes": first_value(known, ["genes", "gene", "gene_name"]),
            "clinical_class": first_value(known, ["clinical_class", "clinical_significance"]),
            "population_frequency": first_value(known, ["population_frequency", "frequency", "af"]),
            "database": first_value(known, ["database", "source"]),
            "notes": first_value(known, ["notes"])
        }

        variant_known_matches.append(known_match)
        known_match_rows.append(known_match)

    variant_disease_matches = disease_matches_for_variant(
        variant,
        disease_by_gene,
        disease_by_gene_id
    )
    disease_match_rows.extend(variant_disease_matches)

    pop_freqs = [
        as_float(row.get("population_frequency"))
        for row in variant_known_matches
    ]
    pop_freqs = [value for value in pop_freqs if value is not None and math.isfinite(value)]

    annotated = dict(variant)
    annotated.update({
        "known_sv_match_count": len(variant_known_matches),
        "known_sv_ids": unique_join(row.get("known_variant_id") for row in variant_known_matches),
        "known_sv_databases": unique_join(row.get("database") for row in variant_known_matches),
        "known_sv_clinical_classes": unique_join(row.get("clinical_class") for row in variant_known_matches),
        "known_sv_population_frequencies": unique_join(row.get("population_frequency") for row in variant_known_matches),
        "max_known_population_frequency": max(pop_freqs) if pop_freqs else "",
        "known_sv_match_types": unique_join(row.get("match_type") for row in variant_known_matches),
        "disease_gene_match_count": len(variant_disease_matches),
        "disease_genes": unique_join(row.get("gene") for row in variant_disease_matches),
        "disease_gene_ids": unique_join(row.get("gene_id") for row in variant_disease_matches),
        "disease_gene_roles": unique_join(row.get("gene_role") for row in variant_disease_matches),
        "disease_gene_categories": unique_join(row.get("category") for row in variant_disease_matches),
        "disease_areas": unique_join(row.get("disease_area") for row in variant_disease_matches),
        "disease_gene_evidence_levels": unique_join(row.get("evidence_level") for row in variant_disease_matches),
        "known_disease_context": clinical_context(variant_known_matches, variant_disease_matches),
        "known_disease_evidence_summary": evidence_summary(variant_known_matches, variant_disease_matches)
    })

    output_rows.append(annotated)

extra_fields = [
    "known_sv_match_count",
    "known_sv_ids",
    "known_sv_databases",
    "known_sv_clinical_classes",
    "known_sv_population_frequencies",
    "max_known_population_frequency",
    "known_sv_match_types",
    "disease_gene_match_count",
    "disease_genes",
    "disease_gene_ids",
    "disease_gene_roles",
    "disease_gene_categories",
    "disease_areas",
    "disease_gene_evidence_levels",
    "known_disease_context",
    "known_disease_evidence_summary"
]

output_fields = sv_fields + [field for field in extra_fields if field not in sv_fields]

known_match_fields = [
    "variant_id",
    "original_id",
    "known_variant_id",
    "match_type",
    "coordinate_overlap_bp",
    "variant_reciprocal_overlap",
    "known_reciprocal_overlap",
    "breakpoint_distance_bp",
    "shared_genes",
    "known_svtype",
    "known_sv_class",
    "known_chrom",
    "known_start",
    "known_end",
    "known_genes",
    "clinical_class",
    "population_frequency",
    "database",
    "notes"
]

disease_match_fields = [
    "variant_id",
    "original_id",
    "gene",
    "gene_id",
    "gene_role",
    "category",
    "inheritance_or_context",
    "disease_area",
    "evidence_level",
    "present_in_gene_annotation",
    "notes"
]

write_tsv(ANNOTATED_OUT, output_rows, output_fields)
write_tsv(KNOWN_MATCHES_OUT, known_match_rows, known_match_fields)
write_tsv(DISEASE_MATCHES_OUT, disease_match_rows, disease_match_fields)

summary_rows = [
    {"metric": "structural_variants", "value": len(output_rows)},
    {"metric": "known_sv_records", "value": len(known_rows)},
    {"metric": "known_sv_matches", "value": len(known_match_rows)},
    {
        "metric": "variants_with_known_sv_match",
        "value": sum(1 for row in output_rows if int(row["known_sv_match_count"]) > 0)
    },
    {"metric": "disease_gene_records", "value": len(disease_rows)},
    {"metric": "disease_gene_matches", "value": len(disease_match_rows)},
    {
        "metric": "variants_with_disease_gene_match",
        "value": sum(1 for row in output_rows if int(row["disease_gene_match_count"]) > 0)
    },
    {
        "metric": "variants_with_known_or_disease_annotation",
        "value": sum(
            1 for row in output_rows
            if int(row["known_sv_match_count"]) > 0
            or int(row["disease_gene_match_count"]) > 0
        )
    }
]

write_tsv(SUMMARY_OUT, summary_rows, ["metric", "value"])

clinical_counter = Counter()
for row in output_rows:
    classes = split_values(row.get("known_sv_clinical_classes"))
    if not classes:
        clinical_counter["no_known_sv_match"] += 1
    else:
        for clinical_class in classes:
            clinical_counter[clinical_class] += 1

clinical_rows = [
    {"clinical_class": key, "variant_count": value}
    for key, value in sorted(clinical_counter.items())
]
write_tsv(CLINICAL_SUMMARY_OUT, clinical_rows, ["clinical_class", "variant_count"])

category_counter = Counter()
category_variant_ids = defaultdict(set)

for row in disease_match_rows:
    category = row.get("category") or "uncategorized"
    category_counter[category] += 1
    category_variant_ids[category].add(row.get("variant_id", ""))

category_rows = [
    {
        "category": category,
        "match_count": category_counter[category],
        "variant_count": len(category_variant_ids[category])
    }
    for category in sorted(category_counter)
]
write_tsv(DISEASE_CATEGORY_SUMMARY_OUT, category_rows, ["category", "match_count", "variant_count"])

write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": "PASS" if not any(row["severity"] == "ERROR" for row in issues) else "FAIL",
    "inputs": {
        "annotated_structural_variants": str(SV_INPUT),
        "known_structural_variants": str(KNOWN_SV_INPUT),
        "disease_genes": str(DISEASE_GENE_INPUT)
    },
    "outputs": {
        "known_disease_annotated_structural_variants": str(ANNOTATED_OUT),
        "known_sv_matches": str(KNOWN_MATCHES_OUT),
        "disease_gene_matches": str(DISEASE_MATCHES_OUT),
        "summary": str(SUMMARY_OUT),
        "clinical_class_summary": str(CLINICAL_SUMMARY_OUT),
        "disease_gene_category_summary": str(DISEASE_CATEGORY_SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

html_body = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Known SV and disease gene annotations</title>
</head>
<body>
  <h1>Known SV and disease gene annotations</h1>
  <p>This node adds known structural-variant and disease-gene evidence to context-annotated SVs.</p>

  <h2>Summary</h2>
  <ul>
    <li>Structural variants: <code>{html.escape(str(summary_lookup["structural_variants"]))}</code></li>
    <li>Known SV matches: <code>{html.escape(str(summary_lookup["known_sv_matches"]))}</code></li>
    <li>Variants with known SV match: <code>{html.escape(str(summary_lookup["variants_with_known_sv_match"]))}</code></li>
    <li>Disease-gene matches: <code>{html.escape(str(summary_lookup["disease_gene_matches"]))}</code></li>
    <li>Variants with disease-gene match: <code>{html.escape(str(summary_lookup["variants_with_disease_gene_match"]))}</code></li>
  </ul>

  <h2>Outputs</h2>
  <ul>
    <li><a href="known_disease_annotated_structural_variants.tsv">Known/disease annotated SV table</a></li>
    <li><a href="known_sv_matches.tsv">Known SV matches</a></li>
    <li><a href="disease_gene_matches.tsv">Disease gene matches</a></li>
    <li><a href="clinical_class_summary.tsv">Clinical class summary</a></li>
    <li><a href="disease_gene_category_summary.tsv">Disease gene category summary</a></li>
    <li><a href="known_disease_annotation_summary.tsv">Annotation summary</a></li>
    <li><a href="known_disease_annotation_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(html_body, encoding="utf-8")

status = manifest["status"]
print("Known SV and disease gene annotation complete.")
print(f"Status: {status}")
print(f"Structural variants: {len(output_rows)}")
print(f"Known SV matches: {len(known_match_rows)}")
print(f"Disease gene matches: {len(disease_match_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(
        f"Known SV and disease gene annotation failed. See {ISSUES_OUT}"
    )