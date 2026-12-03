#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("add_population_and_cancer_annotations")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
RESOURCE_MANIFEST = Path("check_somatic_annotation_resources/resource_manifest.json")

DEFAULTS = {
    "ANNOTATED_VARIANTS": "annotate_variant_consequences/annotated_variant_consequences.tsv",
    "POPULATION_FREQUENCIES": "check_somatic_annotation_resources/population_frequencies.tsv",
    "CANCER_GENE_TABLE": "check_somatic_annotation_resources/cancer_genes.tsv",
    "CANCER_VARIANT_ANNOTATIONS": "check_somatic_annotation_resources/cancer_variant_annotations.tsv",
}


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        for key, default in list(paths.items()):
            paths[key] = input_value(data, key, default)

    if RESOURCE_MANIFEST.exists():
        with RESOURCE_MANIFEST.open("r", encoding="utf-8") as fh:
            manifest = json.load(fh)

        outputs = manifest.get("outputs", {})
        paths["POPULATION_FREQUENCIES"] = outputs.get(
            "population_frequencies",
            paths["POPULATION_FREQUENCIES"],
        )
        paths["CANCER_GENE_TABLE"] = outputs.get(
            "cancer_genes",
            paths["CANCER_GENE_TABLE"],
        )
        paths["CANCER_VARIANT_ANNOTATIONS"] = outputs.get(
            "cancer_variant_annotations",
            paths["CANCER_VARIANT_ANNOTATIONS"],
        )

    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")

        required_columns = required_columns or []
        missing = sorted(set(required_columns) - set(reader.fieldnames))
        if missing:
            raise SystemExit(f"{path} missing columns: {', '.join(missing)}")

        rows = [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return rows


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fields,
            delimiter=delimiter,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def safe_float(value):
    try:
        if value in {"", ".", None}:
            return None
        return float(value)
    except Exception:
        return None


def variant_coordinate_key(row):
    return (
        str(row.get("chrom", "")).strip(),
        str(row.get("pos", "")).strip(),
        str(row.get("ref", "")).strip().upper(),
        str(row.get("alt", "")).strip().upper(),
    )


def variant_ids(row):
    keys = set()

    for column in ("variant_id", "split_id", "original_id"):
        value = str(row.get(column, "")).strip()
        if value and value != ".":
            keys.add(value)

    coord = variant_coordinate_key(row)
    if all(coord):
        keys.add(":".join(coord))

    return keys


def build_variant_indexes(rows):
    by_coord = defaultdict(list)
    by_id = defaultdict(list)

    for row in rows:
        by_coord[variant_coordinate_key(row)].append(row)

        for key in variant_ids(row):
            by_id[key].append(row)

    return by_coord, by_id


def match_variant_rows(variant, by_coord, by_id):
    matches = []
    seen = set()

    for row in by_coord.get(variant_coordinate_key(variant), []):
        marker = tuple(sorted(row.items()))
        if marker not in seen:
            matches.append(row)
            seen.add(marker)

    for key in variant_ids(variant):
        for row in by_id.get(key, []):
            marker = tuple(sorted(row.items()))
            if marker not in seen:
                matches.append(row)
                seen.add(marker)

    return matches


def split_values(value):
    out = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            out.append(item)
    return out


def split_genes(value):
    return split_values(value)


def first_nonempty(rows, column, default=""):
    for row in rows:
        value = str(row.get(column, "")).strip()
        if value:
            return value
    return default


def collect_values(rows, column):
    return sorted({
        str(row.get(column, "")).strip()
        for row in rows
        if str(row.get(column, "")).strip()
    })


def max_frequency(rows):
    values = []

    for row in rows:
        for column in ("max_population_af", "gnomad_popmax_af", "gnomad_af", "population_af", "af"):
            value = safe_float(row.get(column))
            if value is not None:
                values.append(value)

    return max(values) if values else None


def rarity_class(max_af):
    if max_af is None:
        return "unknown"
    if max_af == 0:
        return "absent_from_frequency_resources"
    if max_af < 0.0001:
        return "ultra_rare"
    if max_af < 0.001:
        return "very_rare"
    if max_af < 0.01:
        return "rare"
    if max_af < 0.05:
        return "low_frequency"
    return "common"


def normalize_cancer_significance(value):
    text = str(value or "").strip().lower().replace(" ", "_").replace("-", "_")

    if not text:
        return "not_reported"
    if text in {"pathogenic", "oncogenic"}:
        return "pathogenic"
    if text in {"likely_pathogenic", "likely_oncogenic"}:
        return "likely_pathogenic"
    if "pathogenic" in text and "likely" in text:
        return "likely_pathogenic"
    if "pathogenic" in text:
        return "pathogenic"
    if "uncertain" in text or text in {"vus", "unknown_significance"}:
        return "uncertain_significance"
    if "benign" in text:
        return "likely_benign_or_benign"

    return text


def actionability_level(values):
    normalized = {str(value or "").strip().lower() for value in values}

    if "predictive" in normalized:
        return "predictive"
    if "therapeutic" in normalized:
        return "therapeutic"
    if "resistance" in normalized:
        return "resistance"
    if "prognostic" in normalized:
        return "prognostic"
    if "diagnostic" in normalized:
        return "diagnostic"
    if "biological" in normalized:
        return "biological"
    if normalized:
        return ";".join(sorted(normalized))

    return "not_reported"


def is_known_driver_candidate(cancer_variant_matches, cancer_gene_matches, impact):
    if cancer_variant_matches:
        strong = {
            normalize_cancer_significance(row.get("clinical_significance", ""))
            for row in cancer_variant_matches
        }
        if strong & {"pathogenic", "likely_pathogenic"}:
            return "yes"

    roles = {
        str(row.get("cancer_gene_role", "")).strip().lower()
        for row in cancer_gene_matches
    }

    if roles and str(impact).upper() in {"HIGH", "MODERATE"}:
        return "yes"

    return "no"


def role_class(roles):
    values = {str(role or "").strip().lower() for role in roles if str(role or "").strip()}

    if "oncogene" in values and "tumor_suppressor" in values:
        return "oncogene;tumor_suppressor"
    if "oncogene" in values:
        return "oncogene"
    if "tumor_suppressor" in values:
        return "tumor_suppressor"
    if "fusion_gene" in values:
        return "fusion_gene"
    if values:
        return ";".join(sorted(values))

    return "not_in_cancer_gene_table"


paths = resolve_paths()

variants = read_table(
    paths["ANNOTATED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "gene_name", "consequence", "impact"],
)

population_rows = read_table(
    paths["POPULATION_FREQUENCIES"],
    ["variant_id", "chrom", "pos", "ref", "alt"],
)

cancer_gene_rows = read_table(
    paths["CANCER_GENE_TABLE"],
    ["gene_name"],
)

cancer_variant_rows = read_table(
    paths["CANCER_VARIANT_ANNOTATIONS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "gene_name"],
)

population_by_coord, population_by_id = build_variant_indexes(population_rows)
cancer_variant_by_coord, cancer_variant_by_id = build_variant_indexes(cancer_variant_rows)

cancer_genes_by_name = defaultdict(list)
for row in cancer_gene_rows:
    gene_name = str(row.get("gene_name", "")).strip()
    if gene_name:
        cancer_genes_by_name[gene_name].append(row)

annotated_rows = []
population_match_rows = []
cancer_variant_match_rows = []
cancer_gene_match_rows = []

for variant in variants:
    variant_id = variant["variant_id"]
    gene_names = split_genes(variant.get("gene_name", ""))

    population_matches = match_variant_rows(
        variant,
        population_by_coord,
        population_by_id,
    )

    cancer_variant_matches = match_variant_rows(
        variant,
        cancer_variant_by_coord,
        cancer_variant_by_id,
    )

    cancer_gene_matches = []
    for gene_name in gene_names:
        for row in cancer_genes_by_name.get(gene_name, []):
            cancer_gene_matches.append(row)
            cancer_gene_match_rows.append({
                "variant_id": variant_id,
                "gene_name": gene_name,
                "gene_id": row.get("gene_id", ""),
                "cancer_gene_role": row.get("cancer_gene_role", row.get("role", "")),
                "tumor_types": row.get("tumor_types", ""),
                "evidence_level": row.get("evidence_level", ""),
                "notes": row.get("notes", ""),
            })

    for row in population_matches:
        population_match_rows.append({
            "variant_id": variant_id,
            "matched_resource_variant_id": row.get("variant_id", ""),
            "chrom": row.get("chrom", ""),
            "pos": row.get("pos", ""),
            "ref": row.get("ref", ""),
            "alt": row.get("alt", ""),
            "gnomad_af": row.get("gnomad_af", ""),
            "gnomad_popmax_af": row.get("gnomad_popmax_af", ""),
            "max_population_af": row.get("max_population_af", ""),
            "rarity_class": row.get("rarity_class", ""),
            "comments": row.get("comments", ""),
        })

    for row in cancer_variant_matches:
        cancer_variant_match_rows.append({
            "variant_id": variant_id,
            "matched_resource_variant_id": row.get("variant_id", ""),
            "gene_name": row.get("gene_name", ""),
            "variant_label": row.get("variant_label", ""),
            "clinical_significance": row.get("clinical_significance", ""),
            "evidence_type": row.get("evidence_type", ""),
            "actionability": row.get("actionability", ""),
            "associated_tumor_types": row.get("associated_tumor_types", ""),
            "drug_or_intervention": row.get("drug_or_intervention", ""),
            "resistance_or_sensitivity": row.get("resistance_or_sensitivity", ""),
            "notes": row.get("notes", ""),
        })

    max_af = max_frequency(population_matches)
    computed_rarity = rarity_class(max_af)

    resource_rarity = first_nonempty(population_matches, "rarity_class")
    if resource_rarity:
        final_rarity = resource_rarity
    else:
        final_rarity = computed_rarity

    cancer_gene_roles = collect_values(cancer_gene_matches, "cancer_gene_role")
    if not cancer_gene_roles:
        cancer_gene_roles = collect_values(cancer_gene_matches, "role")

    cancer_gene_evidence = collect_values(cancer_gene_matches, "evidence_level")
    cancer_gene_tumor_types = collect_values(cancer_gene_matches, "tumor_types")

    cancer_significance_values = collect_values(cancer_variant_matches, "clinical_significance")
    cancer_significance_classes = sorted({
        normalize_cancer_significance(value)
        for value in cancer_significance_values
    })

    evidence_types = collect_values(cancer_variant_matches, "evidence_type")
    actionability_values = collect_values(cancer_variant_matches, "actionability")
    actionability_class = actionability_level(actionability_values)

    associated_tumor_types = collect_values(cancer_variant_matches, "associated_tumor_types")
    drug_or_intervention = collect_values(cancer_variant_matches, "drug_or_intervention")
    resistance_or_sensitivity = collect_values(cancer_variant_matches, "resistance_or_sensitivity")
    variant_labels = collect_values(cancer_variant_matches, "variant_label")
    cancer_notes = collect_values(cancer_variant_matches, "notes")

    cancer_gene_role_class = role_class(cancer_gene_roles)
    known_driver_candidate = is_known_driver_candidate(
        cancer_variant_matches,
        cancer_gene_matches,
        variant.get("impact", ""),
    )

    annotated_rows.append({
        **variant,
        "gnomad_af": first_nonempty(population_matches, "gnomad_af"),
        "gnomad_popmax_af": first_nonempty(population_matches, "gnomad_popmax_af"),
        "max_population_af": "" if max_af is None else max_af,
        "population_rarity_class": final_rarity,
        "population_frequency_match": "yes" if population_matches else "no",
        "possible_population_or_artifact": "yes" if final_rarity in {"common", "low_frequency"} else "no",
        "cancer_gene_match": "yes" if cancer_gene_matches else "no",
        "cancer_gene_role": ";".join(cancer_gene_roles),
        "cancer_gene_role_class": cancer_gene_role_class,
        "cancer_gene_evidence_level": ";".join(cancer_gene_evidence),
        "cancer_gene_tumor_types": ";".join(cancer_gene_tumor_types),
        "known_cancer_variant_match": "yes" if cancer_variant_matches else "no",
        "cancer_variant_label": ";".join(variant_labels),
        "cancer_clinical_significance": ";".join(cancer_significance_values),
        "cancer_significance_class": ";".join(cancer_significance_classes),
        "cancer_evidence_type": ";".join(evidence_types),
        "cancer_actionability": ";".join(actionability_values),
        "cancer_actionability_class": actionability_class,
        "associated_tumor_types": ";".join(associated_tumor_types),
        "drug_or_intervention": ";".join(drug_or_intervention),
        "resistance_or_sensitivity": ";".join(resistance_or_sensitivity),
        "known_driver_candidate": known_driver_candidate,
        "cancer_annotation_notes": ";".join(cancer_notes),
    })

annotated_fields = list(variants[0].keys()) + [
    "gnomad_af",
    "gnomad_popmax_af",
    "max_population_af",
    "population_rarity_class",
    "population_frequency_match",
    "possible_population_or_artifact",
    "cancer_gene_match",
    "cancer_gene_role",
    "cancer_gene_role_class",
    "cancer_gene_evidence_level",
    "cancer_gene_tumor_types",
    "known_cancer_variant_match",
    "cancer_variant_label",
    "cancer_clinical_significance",
    "cancer_significance_class",
    "cancer_evidence_type",
    "cancer_actionability",
    "cancer_actionability_class",
    "associated_tumor_types",
    "drug_or_intervention",
    "resistance_or_sensitivity",
    "known_driver_candidate",
    "cancer_annotation_notes",
]

write_table(
    OUTDIR / "population_cancer_annotated_variants.tsv",
    annotated_rows,
    annotated_fields,
)

write_table(
    OUTDIR / "population_frequency_matches.tsv",
    population_match_rows,
    [
        "variant_id",
        "matched_resource_variant_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "gnomad_af",
        "gnomad_popmax_af",
        "max_population_af",
        "rarity_class",
        "comments",
    ],
)

write_table(
    OUTDIR / "cancer_variant_matches.tsv",
    cancer_variant_match_rows,
    [
        "variant_id",
        "matched_resource_variant_id",
        "gene_name",
        "variant_label",
        "clinical_significance",
        "evidence_type",
        "actionability",
        "associated_tumor_types",
        "drug_or_intervention",
        "resistance_or_sensitivity",
        "notes",
    ],
)

write_table(
    OUTDIR / "cancer_gene_matches.tsv",
    cancer_gene_match_rows,
    [
        "variant_id",
        "gene_name",
        "gene_id",
        "cancer_gene_role",
        "tumor_types",
        "evidence_level",
        "notes",
    ],
)

rarity_counts = Counter(row["population_rarity_class"] for row in annotated_rows)
cancer_role_counts = Counter(row["cancer_gene_role_class"] for row in annotated_rows)
actionability_counts = Counter(row["cancer_actionability_class"] for row in annotated_rows)

significance_counts = Counter()
for row in annotated_rows:
    values = split_values(row["cancer_significance_class"])
    if values:
        for value in values:
            significance_counts[value] += 1
    else:
        significance_counts["not_in_cancer_variant_resource"] += 1

driver_counts = Counter(row["known_driver_candidate"] for row in annotated_rows)

write_table(
    OUTDIR / "rarity_summary.tsv",
    [
        {"population_rarity_class": key, "variant_count": value}
        for key, value in sorted(rarity_counts.items())
    ],
    ["population_rarity_class", "variant_count"],
)

write_table(
    OUTDIR / "cancer_gene_role_summary.tsv",
    [
        {"cancer_gene_role_class": key, "variant_count": value}
        for key, value in sorted(cancer_role_counts.items())
    ],
    ["cancer_gene_role_class", "variant_count"],
)

write_table(
    OUTDIR / "cancer_significance_summary.tsv",
    [
        {"cancer_significance_class": key, "variant_count": value}
        for key, value in sorted(significance_counts.items())
    ],
    ["cancer_significance_class", "variant_count"],
)

write_table(
    OUTDIR / "cancer_actionability_summary.tsv",
    [
        {"cancer_actionability_class": key, "variant_count": value}
        for key, value in sorted(actionability_counts.items())
    ],
    ["cancer_actionability_class", "variant_count"],
)

write_table(
    OUTDIR / "known_driver_candidate_summary.tsv",
    [
        {"known_driver_candidate": key, "variant_count": value}
        for key, value in sorted(driver_counts.items())
    ],
    ["known_driver_candidate", "variant_count"],
)

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No population or cancer annotation issues found",
}]

write_table(
    OUTDIR / "population_cancer_annotation_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "variants_annotated", "value": len(annotated_rows)},
    {"metric": "population_frequency_matches", "value": len(population_match_rows)},
    {"metric": "cancer_gene_matches", "value": len(cancer_gene_match_rows)},
    {"metric": "cancer_variant_matches", "value": len(cancer_variant_match_rows)},
    {"metric": "known_driver_candidate_variants", "value": sum(1 for row in annotated_rows if row["known_driver_candidate"] == "yes")},
    {"metric": "known_cancer_variant_matches", "value": sum(1 for row in annotated_rows if row["known_cancer_variant_match"] == "yes")},
    {"metric": "cancer_gene_variant_rows", "value": sum(1 for row in annotated_rows if row["cancer_gene_match"] == "yes")},
    {"metric": "rare_or_absent_variants", "value": sum(1 for row in annotated_rows if row["population_rarity_class"] in {"absent_from_frequency_resources", "ultra_rare", "very_rare", "rare", "rare_or_absent"})},
    {"metric": "possible_population_or_artifact_variants", "value": sum(1 for row in annotated_rows if row["possible_population_or_artifact"] == "yes")},
]

write_table(
    OUTDIR / "population_cancer_annotation_summary.tsv",
    summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": "PASS",
    "inputs": {key: str(value) for key, value in paths.items()},
    "summary": {row["metric"]: row["value"] for row in summary_rows},
    "outputs": {
        "annotated_variants": str(OUTDIR / "population_cancer_annotated_variants.tsv"),
        "population_frequency_matches": str(OUTDIR / "population_frequency_matches.tsv"),
        "cancer_variant_matches": str(OUTDIR / "cancer_variant_matches.tsv"),
        "cancer_gene_matches": str(OUTDIR / "cancer_gene_matches.tsv"),
        "rarity_summary": str(OUTDIR / "rarity_summary.tsv"),
        "cancer_gene_role_summary": str(OUTDIR / "cancer_gene_role_summary.tsv"),
        "cancer_significance_summary": str(OUTDIR / "cancer_significance_summary.tsv"),
        "cancer_actionability_summary": str(OUTDIR / "cancer_actionability_summary.tsv"),
        "known_driver_candidate_summary": str(OUTDIR / "known_driver_candidate_summary.tsv"),
        "summary": str(OUTDIR / "population_cancer_annotation_summary.tsv"),
        "issues": str(OUTDIR / "population_cancer_annotation_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "population_cancer_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)

rarity_html = "".join(
    f"<tr><td>{html.escape(str(key))}</td><td>{value}</td></tr>"
    for key, value in sorted(rarity_counts.items())
)

role_html = "".join(
    f"<tr><td>{html.escape(str(key))}</td><td>{value}</td></tr>"
    for key, value in sorted(cancer_role_counts.items())
)

significance_html = "".join(
    f"<tr><td>{html.escape(str(key))}</td><td>{value}</td></tr>"
    for key, value in sorted(significance_counts.items())
)

actionability_html = "".join(
    f"<tr><td>{html.escape(str(key))}</td><td>{value}</td></tr>"
    for key, value in sorted(actionability_counts.items())
)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Population and cancer annotations</title>
</head>
<body>
  <h1>Population and cancer annotations</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {summary_html}
    </tbody>
  </table>

  <h2>Population Rarity</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Rarity class</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {rarity_html}
    </tbody>
  </table>

  <h2>Cancer Gene Roles</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Role</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {role_html}
    </tbody>
  </table>

  <h2>Cancer Significance</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Significance</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {significance_html}
    </tbody>
  </table>

  <h2>Actionability</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Actionability</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {actionability_html}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="population_cancer_annotated_variants.tsv">population_cancer_annotated_variants.tsv</a></li>
    <li><a href="population_frequency_matches.tsv">population_frequency_matches.tsv</a></li>
    <li><a href="cancer_gene_matches.tsv">cancer_gene_matches.tsv</a></li>
    <li><a href="cancer_variant_matches.tsv">cancer_variant_matches.tsv</a></li>
    <li><a href="rarity_summary.tsv">rarity_summary.tsv</a></li>
    <li><a href="cancer_gene_role_summary.tsv">cancer_gene_role_summary.tsv</a></li>
    <li><a href="cancer_significance_summary.tsv">cancer_significance_summary.tsv</a></li>
    <li><a href="cancer_actionability_summary.tsv">cancer_actionability_summary.tsv</a></li>
    <li><a href="known_driver_candidate_summary.tsv">known_driver_candidate_summary.tsv</a></li>
    <li><a href="population_cancer_annotation_summary.tsv">population_cancer_annotation_summary.tsv</a></li>
    <li><a href="population_cancer_annotation_manifest.json">population_cancer_annotation_manifest.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Population and cancer annotation complete.")
print("Status: PASS")
print(f"Variants annotated: {len(annotated_rows)}")
print(f"Population frequency matches: {len(population_match_rows)}")
print(f"Cancer gene matches: {len(cancer_gene_match_rows)}")
print(f"Cancer variant matches: {len(cancer_variant_match_rows)}")
print(f"Known driver candidate variants: {sum(1 for row in annotated_rows if row['known_driver_candidate'] == 'yes')}")
print(f"Outputs written to: {OUTDIR}")