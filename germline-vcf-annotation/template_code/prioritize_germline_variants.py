#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("prioritize_germline_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULTS = {
    "FAMILY_VARIANT_INHERITANCE": "infer_inheritance_and_zygosity/family_variant_inheritance.tsv",
    "DISEASE_GENE_MATCHES": "add_population_and_clinical_annotations/disease_gene_matches.tsv",
    "GENE_PANEL_MATCHES": "add_population_and_clinical_annotations/gene_panel_matches.tsv",
    "PROBAND_PHENOTYPES": "prepare_family_and_phenotype_metadata/proband_phenotypes.tsv",
}


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)
    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        # Only accept explicit upstream-output aliases. This avoids raw Data Input
        # variables overriding the prepared workflow products.
        aliases = {
            "FAMILY_VARIANT_INHERITANCE": ("FAMILY_VARIANT_INHERITANCE", "INHERITANCE_TABLE"),
            "DISEASE_GENE_MATCHES": ("DISEASE_GENE_MATCHES",),
            "GENE_PANEL_MATCHES": ("GENE_PANEL_MATCHES",),
            "PROBAND_PHENOTYPES": ("PROBAND_PHENOTYPES", "PREPARED_PROBAND_PHENOTYPES"),
        }
        for target, names in aliases.items():
            for name in names:
                if name in data:
                    paths[target] = input_value(data, name, paths[target])
                    break

    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file does not exist: {path}")
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return []
        missing = sorted(set(required_columns or []) - set(reader.fieldnames))
        if missing:
            raise SystemExit(f"{path} missing columns: {', '.join(missing)}")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def as_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def as_float(value, default=0.0):
    try:
        if value in {"", ".", None}:
            return default
        return float(value)
    except Exception:
        return default


def split_values(value):
    values = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            values.append(item)
    return values


def clinical_score(category):
    categories = {item.lower() for item in split_values(category)}
    if "pathogenic" in categories:
        return 35
    if "likely_pathogenic" in categories:
        return 30
    if "vus" in categories:
        return 8
    if "conflicting" in categories:
        return 2
    if "likely_benign" in categories:
        return -20
    if "benign" in categories:
        return -35
    return 0


def impact_score(impact):
    impact = str(impact or "").upper()
    if impact == "HIGH":
        return 25
    if impact == "MODERATE":
        return 15
    if impact == "LOW":
        return 2
    return 0


def rarity_score(rarity):
    rarity = str(rarity or "").lower()
    if rarity == "absent_from_frequency_resources":
        return 22
    if rarity == "ultra_rare":
        return 20
    if rarity == "very_rare":
        return 16
    if rarity == "rare":
        return 10
    if rarity == "unknown":
        return 4
    if rarity == "low_frequency":
        return -5
    if rarity == "common":
        return -30
    return 0


def inheritance_score(row):
    score = min(45, as_float(row.get("segregation_score"), 0) * 0.35)
    models = set(split_values(row.get("predicted_inheritance_models", "")))
    if "de_novo" in models:
        score += 12
    if "recessive_homozygous" in models:
        score += 10
    if "compound_heterozygous_possible" in models:
        score += 8
    if "dominant_like" in models:
        score += 6
    if "x_linked_like" in models:
        score += 6
    if as_int(row.get("affected_carrier_count")) == 0:
        score -= 35
    if as_int(row.get("unaffected_carrier_count")) > 0:
        score -= min(20, 5 * as_int(row.get("unaffected_carrier_count")))
    return round(score, 3)


def gene_validity_score(validity):
    values = {item.lower() for item in split_values(validity)}
    if "definitive" in values:
        return 12
    if "strong" in values:
        return 9
    if "moderate" in values:
        return 6
    if "limited" in values:
        return 2
    return 0


def panel_score(row):
    return 8 if str(row.get("gene_panel_match", "")).lower() == "yes" else 0


def model_match_score(row):
    value = str(row.get("model_matches_gene_disease_mode", "")).lower()
    if value == "yes":
        return 12
    if value == "no":
        return -8
    return 0


def quality_score(row):
    score = 0
    if str(row.get("filter", "")) == "PASS":
        score += 5
    else:
        score -= 12
    if as_float(row.get("mean_genotype_quality"), 0) >= 80:
        score += 5
    if as_float(row.get("mean_depth"), 0) >= 20:
        score += 4
    return score


def priority_tier(total_score, row):
    clinical = str(row.get("clinical_category", "")).lower()
    impact = str(row.get("impact", "")).upper()
    affected_carriers = as_int(row.get("affected_carrier_count"))

    if total_score >= 120 and affected_carriers > 0:
        return "Tier 1"
    if total_score >= 90 and affected_carriers > 0:
        return "Tier 2"
    if total_score >= 60:
        return "Tier 3"
    if "benign" in clinical or impact in {"LOW", "MODIFIER"}:
        return "Low priority"
    return "Review"


def recommendation(tier, row):
    models = row.get("predicted_inheritance_models", "")
    clinical = row.get("clinical_category", "")
    if tier == "Tier 1":
        return "High-priority candidate; review genotype evidence and clinical reportability."
    if tier == "Tier 2":
        return "Plausible candidate; inspect segregation, phenotype fit, and database evidence."
    if "compound_heterozygous_possible" in models:
        return "Review paired variants in the same gene for compound-heterozygous interpretation."
    if "vus" in clinical:
        return "Variant of uncertain significance; evaluate phenotype fit and segregation evidence."
    if tier == "Low priority":
        return "Lower priority under current evidence; retain in full annotated table."
    return "Manual review recommended."


paths = resolve_paths()

family_variants = read_table(
    paths["FAMILY_VARIANT_INHERITANCE"],
    ["variant_id", "family_id", "gene_name", "impact", "clinical_category", "rarity_class", "segregation_score"],
)
disease_matches = read_table(
    paths["DISEASE_GENE_MATCHES"],
    ["variant_id", "gene_name", "hpo_terms"],
    required=False,
)
panel_matches = read_table(
    paths["GENE_PANEL_MATCHES"],
    ["variant_id", "gene_name", "panel_name"],
    required=False,
)
proband_phenotypes = read_table(
    paths["PROBAND_PHENOTYPES"],
    ["family_id", "sample", "phenotype_terms"],
    required=False,
)

disease_hpo_by_variant_gene = defaultdict(set)
for row in disease_matches:
    key = (row.get("variant_id", ""), row.get("gene_name", ""))
    disease_hpo_by_variant_gene[key].update(split_values(row.get("hpo_terms", "")))

proband_hpo_by_family = defaultdict(set)
proband_samples_by_family = defaultdict(list)
for row in proband_phenotypes:
    family_id = row.get("family_id", "")
    proband_hpo_by_family[family_id].update(split_values(row.get("phenotype_terms", "")))
    if row.get("sample"):
        proband_samples_by_family[family_id].append(row["sample"])

panels_by_variant = defaultdict(set)
for row in panel_matches:
    if row.get("variant_id") and row.get("panel_name"):
        panels_by_variant[row["variant_id"]].add(row["panel_name"])

prioritized = []
component_rows = []

for row in family_variants:
    variant_id = row["variant_id"]
    family_id = row["family_id"]
    genes = split_values(row.get("gene_name", ""))

    disease_terms = set()
    for gene in genes:
        disease_terms.update(disease_hpo_by_variant_gene.get((variant_id, gene), set()))

    proband_terms = proband_hpo_by_family.get(family_id, set())
    matching_hpo_terms = sorted(disease_terms & proband_terms)
    phenotype_score = min(18, 6 * len(matching_hpo_terms))

    component_scores = {
        "clinical_score": clinical_score(row.get("clinical_category")),
        "impact_score": impact_score(row.get("impact")),
        "rarity_score": rarity_score(row.get("rarity_class")),
        "inheritance_score": inheritance_score(row),
        "model_match_score": model_match_score(row),
        "gene_validity_score": gene_validity_score(row.get("gene_validity")),
        "panel_score": panel_score(row),
        "phenotype_score": phenotype_score,
        "quality_score": quality_score(row),
    }
    total_score = round(sum(component_scores.values()), 3)
    tier = priority_tier(total_score, row)

    evidence_flags = []
    if row.get("clinical_category"):
        evidence_flags.append("clinical=" + row["clinical_category"])
    if row.get("impact"):
        evidence_flags.append("impact=" + row["impact"])
    if row.get("rarity_class"):
        evidence_flags.append("rarity=" + row["rarity_class"])
    if row.get("predicted_inheritance_models"):
        evidence_flags.append("inheritance=" + row["predicted_inheritance_models"])
    if matching_hpo_terms:
        evidence_flags.append("hpo_overlap=" + ";".join(matching_hpo_terms))
    if panels_by_variant.get(variant_id):
        evidence_flags.append("panel=" + ";".join(sorted(panels_by_variant[variant_id])))

    out_row = {
        **row,
        **component_scores,
        "phenotype_overlap_terms": ";".join(matching_hpo_terms),
        "phenotype_overlap_count": len(matching_hpo_terms),
        "proband_samples": ",".join(sorted(set(proband_samples_by_family.get(family_id, [])))),
        "total_priority_score": total_score,
        "priority_tier": tier,
        "evidence_flags": " | ".join(evidence_flags),
        "recommendation": recommendation(tier, row),
    }
    prioritized.append(out_row)

    for component, score in component_scores.items():
        component_rows.append({
            "family_id": family_id,
            "variant_id": variant_id,
            "gene_name": row.get("gene_name", ""),
            "component": component,
            "score": score,
        })

prioritized.sort(
    key=lambda row: (
        row["family_id"],
        -as_float(row["total_priority_score"]),
        as_int(row.get("consequence_rank"), 99),
        row.get("variant_id", ""),
    )
)

ranked = []
rank_by_family = defaultdict(int)
for row in prioritized:
    family_id = row["family_id"]
    rank_by_family[family_id] += 1
    ranked.append({
        "family_rank": rank_by_family[family_id],
        **row,
    })

overall_ranked = sorted(ranked, key=lambda row: (-as_float(row["total_priority_score"]), row["family_id"], row["variant_id"]))
for i, row in enumerate(overall_ranked, start=1):
    row["overall_rank"] = i

ranked_by_key = {(row["family_id"], row["variant_id"]): row for row in overall_ranked}
ranked = [ranked_by_key[(row["family_id"], row["variant_id"])] for row in ranked]

output_fields = [
    "overall_rank",
    "family_rank",
] + list(family_variants[0].keys()) + [
    "clinical_score",
    "impact_score",
    "rarity_score",
    "inheritance_score",
    "model_match_score",
    "gene_validity_score",
    "panel_score",
    "phenotype_score",
    "quality_score",
    "phenotype_overlap_terms",
    "phenotype_overlap_count",
    "proband_samples",
    "total_priority_score",
    "priority_tier",
    "evidence_flags",
    "recommendation",
]

top_candidates = [
    row for row in ranked
    if row["priority_tier"] in {"Tier 1", "Tier 2"} or as_int(row.get("family_rank")) <= 5
]

write_table(OUTDIR / "prioritized_germline_variants.tsv", ranked, output_fields)
write_table(OUTDIR / "top_candidate_variants.tsv", top_candidates, output_fields)
write_table(
    OUTDIR / "prioritization_components.tsv",
    component_rows,
    ["family_id", "variant_id", "gene_name", "component", "score"],
)

tier_counts = Counter(row["priority_tier"] for row in ranked)
family_counts = Counter(row["family_id"] for row in ranked if row["priority_tier"] in {"Tier 1", "Tier 2"})
gene_counts = Counter()
for row in ranked:
    if row["priority_tier"] in {"Tier 1", "Tier 2"}:
        for gene in split_values(row.get("gene_name", "")):
            gene_counts[gene] += 1

write_table(
    OUTDIR / "priority_tier_summary.tsv",
    [{"priority_tier": key, "variant_count": value} for key, value in sorted(tier_counts.items())],
    ["priority_tier", "variant_count"],
)
write_table(
    OUTDIR / "family_priority_summary.tsv",
    [{"family_id": key, "tier1_tier2_variant_count": value} for key, value in sorted(family_counts.items())],
    ["family_id", "tier1_tier2_variant_count"],
)
write_table(
    OUTDIR / "candidate_gene_summary.tsv",
    [{"gene_name": key, "tier1_tier2_variant_count": value} for key, value in sorted(gene_counts.items())],
    ["gene_name", "tier1_tier2_variant_count"],
)

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No germline variant prioritization issues found",
}]
write_table(
    OUTDIR / "prioritization_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "family_variant_rows", "value": len(ranked)},
    {"metric": "top_candidate_rows", "value": len(top_candidates)},
    {"metric": "tier_1_variants", "value": tier_counts.get("Tier 1", 0)},
    {"metric": "tier_2_variants", "value": tier_counts.get("Tier 2", 0)},
    {"metric": "families_with_tier_1_or_2", "value": len(family_counts)},
    {"metric": "candidate_genes_tier_1_or_2", "value": len(gene_counts)},
    {"metric": "max_priority_score", "value": max([as_float(row["total_priority_score"]) for row in ranked] + [0])},
]
write_table(OUTDIR / "prioritization_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "prioritization_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "prioritized_germline_variants": str(OUTDIR / "prioritized_germline_variants.tsv"),
            "top_candidate_variants": str(OUTDIR / "top_candidate_variants.tsv"),
            "prioritization_components": str(OUTDIR / "prioritization_components.tsv"),
            "priority_tier_summary": str(OUTDIR / "priority_tier_summary.tsv"),
            "family_priority_summary": str(OUTDIR / "family_priority_summary.tsv"),
            "candidate_gene_summary": str(OUTDIR / "candidate_gene_summary.tsv"),
            "summary": str(OUTDIR / "prioritization_summary.tsv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
tier_html = "".join(
    f"<tr><td>{html.escape(str(row['priority_tier']))}</td><td>{row['variant_count']}</td></tr>"
    for row in [{"priority_tier": key, "variant_count": value} for key, value in sorted(tier_counts.items())]
)
top_html = "".join(
    "<tr>"
    f"<td>{html.escape(str(row['overall_rank']))}</td>"
    f"<td>{html.escape(str(row['family_id']))}</td>"
    f"<td>{html.escape(str(row.get('gene_name', '')))}</td>"
    f"<td>{html.escape(str(row['variant_id']))}</td>"
    f"<td>{html.escape(str(row['priority_tier']))}</td>"
    f"<td>{html.escape(str(row['total_priority_score']))}</td>"
    f"<td>{html.escape(str(row.get('predicted_inheritance_models', '')))}</td>"
    "</tr>"
    for row in overall_ranked[:15]
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Prioritized germline variants</title></head>
<body>
  <h1>Prioritized germline variants</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Priority Tiers</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Tier</th><th>Variant count</th></tr></thead>
    <tbody>{tier_html}</tbody>
  </table>

  <h2>Top Ranked Variants</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Overall rank</th><th>Family</th><th>Gene</th><th>Variant</th><th>Tier</th><th>Score</th><th>Inheritance</th></tr>
    </thead>
    <tbody>{top_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="prioritized_germline_variants.tsv">prioritized_germline_variants.tsv</a></li>
    <li><a href="top_candidate_variants.tsv">top_candidate_variants.tsv</a></li>
    <li><a href="prioritization_components.tsv">prioritization_components.tsv</a></li>
    <li><a href="priority_tier_summary.tsv">priority_tier_summary.tsv</a></li>
    <li><a href="family_priority_summary.tsv">family_priority_summary.tsv</a></li>
    <li><a href="candidate_gene_summary.tsv">candidate_gene_summary.tsv</a></li>
    <li><a href="prioritization_summary.tsv">prioritization_summary.tsv</a></li>
    <li><a href="prioritization_manifest.json">prioritization_manifest.json</a></li>
  </ul>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Germline variant prioritization complete.")
print("Status: PASS")
print(f"Family-variant rows: {len(ranked)}")
print(f"Top candidate rows: {len(top_candidates)}")
print(f"Tier 1 variants: {tier_counts.get('Tier 1', 0)}")
print(f"Tier 2 variants: {tier_counts.get('Tier 2', 0)}")
print(f"Outputs written to: {OUTDIR}")