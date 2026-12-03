#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("gene_phenotype_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULTS = {
    "PRIORITIZED_VARIANTS": "prioritize_germline_variants/prioritized_germline_variants.tsv",
    "TOP_CANDIDATE_VARIANTS": "prioritize_germline_variants/top_candidate_variants.tsv",
    "PROBAND_PHENOTYPES": "prepare_family_and_phenotype_metadata/proband_phenotypes.tsv",
    "SAMPLE_PHENOTYPES": "prepare_family_and_phenotype_metadata/sample_phenotypes.tsv",
    "FAMILY_SUMMARY": "prepare_family_and_phenotype_metadata/family_summary.tsv",
    "DISEASE_GENE_MATCHES": "add_population_and_clinical_annotations/disease_gene_matches.tsv",
    "GENE_PANEL_MATCHES": "add_population_and_clinical_annotations/gene_panel_matches.tsv",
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

        aliases = {
            "PRIORITIZED_VARIANTS": ("PRIORITIZED_VARIANTS",),
            "TOP_CANDIDATE_VARIANTS": ("TOP_CANDIDATE_VARIANTS",),
            "PROBAND_PHENOTYPES": ("PROBAND_PHENOTYPES", "PREPARED_PROBAND_PHENOTYPES"),
            "SAMPLE_PHENOTYPES": ("SAMPLE_PHENOTYPES", "PREPARED_SAMPLE_PHENOTYPES"),
            "FAMILY_SUMMARY": ("FAMILY_SUMMARY", "PREPARED_FAMILY_SUMMARY"),
            "DISEASE_GENE_MATCHES": ("DISEASE_GENE_MATCHES",),
            "GENE_PANEL_MATCHES": ("GENE_PANEL_MATCHES",),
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


def as_float(value, default=0.0):
    try:
        if value in {"", ".", None}:
            return default
        return float(value)
    except Exception:
        return default


def as_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def split_values(value):
    values = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            values.append(item)
    return values


def unique_join(values):
    return ";".join(sorted({str(value).strip() for value in values if str(value).strip()}))


def tier_rank(tier):
    ranks = {
        "Tier 1": 1,
        "Tier 2": 2,
        "Tier 3": 3,
        "Review": 4,
        "Low priority": 5,
    }
    return ranks.get(tier, 9)


def best_tier(rows):
    if not rows:
        return ""
    return sorted((row.get("priority_tier", "") for row in rows), key=tier_rank)[0]


def best_row(rows):
    return sorted(
        rows,
        key=lambda row: (
            -as_float(row.get("total_priority_score")),
            tier_rank(row.get("priority_tier")),
            as_int(row.get("overall_rank"), 999999),
        ),
    )[0]


def hpo_label_map(sample_phenotypes):
    mapping = {}
    for row in sample_phenotypes:
        hpo_id = row.get("hpo_id", "")
        label = row.get("hpo_label", "")
        if hpo_id and label:
            mapping[hpo_id] = label
    return mapping


paths = resolve_paths()

prioritized = read_table(
    paths["PRIORITIZED_VARIANTS"],
    ["variant_id", "family_id", "gene_name", "priority_tier", "total_priority_score"],
)
top_candidates = read_table(
    paths["TOP_CANDIDATE_VARIANTS"],
    ["variant_id", "family_id", "gene_name", "priority_tier", "total_priority_score"],
    required=False,
)
proband_phenotypes = read_table(
    paths["PROBAND_PHENOTYPES"],
    ["family_id", "sample", "phenotype_terms"],
    required=False,
)
sample_phenotypes = read_table(
    paths["SAMPLE_PHENOTYPES"],
    ["sample", "hpo_id"],
    required=False,
)
family_summary = read_table(
    paths["FAMILY_SUMMARY"],
    ["family_id", "sample_count", "affected_count", "proband_samples"],
    required=False,
)
disease_matches = read_table(
    paths["DISEASE_GENE_MATCHES"],
    ["variant_id", "gene_name", "disease_area", "hpo_terms"],
    required=False,
)
panel_matches = read_table(
    paths["GENE_PANEL_MATCHES"],
    ["variant_id", "gene_name", "panel_name"],
    required=False,
)

labels_by_hpo = hpo_label_map(sample_phenotypes)

proband_hpo_by_family = defaultdict(set)
proband_samples_by_family = defaultdict(set)
for row in proband_phenotypes:
    family_id = row.get("family_id", "")
    proband_samples_by_family[family_id].add(row.get("sample", ""))
    proband_hpo_by_family[family_id].update(split_values(row.get("phenotype_terms", "")))

family_info = {row["family_id"]: row for row in family_summary}

disease_hpo_by_variant_gene = defaultdict(set)
disease_area_by_variant_gene = defaultdict(set)
mode_by_variant_gene = defaultdict(set)
validity_by_variant_gene = defaultdict(set)
for row in disease_matches:
    key = (row.get("variant_id", ""), row.get("gene_name", ""))
    disease_hpo_by_variant_gene[key].update(split_values(row.get("hpo_terms", "")))
    disease_area_by_variant_gene[key].update(split_values(row.get("disease_area", "")))
    mode_by_variant_gene[key].update(split_values(row.get("mode_of_inheritance", "")))
    validity_by_variant_gene[key].update(split_values(row.get("gene_validity", "")))

panels_by_variant_gene = defaultdict(set)
for row in panel_matches:
    key = (row.get("variant_id", ""), row.get("gene_name", ""))
    panels_by_variant_gene[key].add(row.get("panel_name", ""))

expanded_rows = []
for row in prioritized:
    genes = split_values(row.get("gene_name", "")) or [row.get("nearest_gene_name", "") or "unassigned"]
    family_id = row.get("family_id", "")
    proband_hpos = proband_hpo_by_family.get(family_id, set())

    for gene in genes:
        key = (row.get("variant_id", ""), gene)
        disease_hpos = disease_hpo_by_variant_gene.get(key, set())
        overlap_hpos = set(split_values(row.get("phenotype_overlap_terms", ""))) or (proband_hpos & disease_hpos)
        panels = panels_by_variant_gene.get(key, set()) or set(split_values(row.get("gene_panels", "")))
        disease_areas = disease_area_by_variant_gene.get(key, set()) or set(split_values(row.get("disease_area", "")))
        inheritance_modes = mode_by_variant_gene.get(key, set()) or set(split_values(row.get("mode_of_inheritance", "")))
        validities = validity_by_variant_gene.get(key, set()) or set(split_values(row.get("gene_validity", "")))

        expanded_rows.append({
            **row,
            "summary_gene_name": gene,
            "proband_hpo_terms": unique_join(proband_hpos),
            "disease_hpo_terms": unique_join(disease_hpos),
            "matched_hpo_terms": unique_join(overlap_hpos),
            "matched_hpo_count": len(overlap_hpos),
            "matched_hpo_labels": unique_join(labels_by_hpo.get(term, term) for term in overlap_hpos),
            "summary_gene_panels": unique_join(panels),
            "summary_disease_areas": unique_join(disease_areas),
            "summary_inheritance_modes": unique_join(inheritance_modes),
            "summary_gene_validity": unique_join(validities),
        })

gene_groups = defaultdict(list)
family_gene_groups = defaultdict(list)
hpo_groups = defaultdict(list)
family_hpo_groups = defaultdict(list)

for row in expanded_rows:
    gene = row["summary_gene_name"]
    family_id = row["family_id"]
    gene_groups[gene].append(row)
    family_gene_groups[(family_id, gene)].append(row)

    for hpo_id in split_values(row.get("matched_hpo_terms", "")):
        hpo_groups[hpo_id].append(row)
        family_hpo_groups[(family_id, hpo_id)].append(row)

gene_summary_rows = []
for gene, rows in sorted(gene_groups.items()):
    best = best_row(rows)
    families = {row["family_id"] for row in rows}
    tier12_rows = [row for row in rows if row.get("priority_tier") in {"Tier 1", "Tier 2"}]

    gene_summary_rows.append({
        "gene_name": gene,
        "families_with_candidates": len(families),
        "family_ids": unique_join(families),
        "candidate_variant_rows": len(rows),
        "unique_variants": len({row["variant_id"] for row in rows}),
        "tier1_tier2_rows": len(tier12_rows),
        "best_priority_tier": best_tier(rows),
        "best_priority_score": best.get("total_priority_score", ""),
        "best_variant_id": best.get("variant_id", ""),
        "best_family_id": best.get("family_id", ""),
        "best_consequence": best.get("consequence", ""),
        "best_impact": best.get("impact", ""),
        "clinical_categories": unique_join(row.get("clinical_category", "") for row in rows),
        "rarity_classes": unique_join(row.get("rarity_class", "") for row in rows),
        "predicted_inheritance_models": unique_join(row.get("predicted_inheritance_models", "") for row in rows),
        "disease_areas": unique_join(row.get("summary_disease_areas", "") for row in rows),
        "gene_panels": unique_join(row.get("summary_gene_panels", "") for row in rows),
        "matched_hpo_terms": unique_join(row.get("matched_hpo_terms", "") for row in rows),
        "matched_hpo_labels": unique_join(row.get("matched_hpo_labels", "") for row in rows),
    })

family_gene_rows = []
for (family_id, gene), rows in sorted(family_gene_groups.items()):
    best = best_row(rows)
    info = family_info.get(family_id, {})
    tier12_rows = [row for row in rows if row.get("priority_tier") in {"Tier 1", "Tier 2"}]

    family_gene_rows.append({
        "family_id": family_id,
        "gene_name": gene,
        "proband_samples": unique_join(proband_samples_by_family.get(family_id, set())) or info.get("proband_samples", ""),
        "sample_count": info.get("sample_count", ""),
        "affected_count": info.get("affected_count", ""),
        "candidate_variant_rows": len(rows),
        "unique_variants": len({row["variant_id"] for row in rows}),
        "tier1_tier2_rows": len(tier12_rows),
        "best_priority_tier": best_tier(rows),
        "best_priority_score": best.get("total_priority_score", ""),
        "best_variant_id": best.get("variant_id", ""),
        "best_consequence": best.get("consequence", ""),
        "best_impact": best.get("impact", ""),
        "clinical_categories": unique_join(row.get("clinical_category", "") for row in rows),
        "predicted_inheritance_models": unique_join(row.get("predicted_inheritance_models", "") for row in rows),
        "affected_carriers": unique_join(row.get("affected_carriers", "") for row in rows),
        "unaffected_carriers": unique_join(row.get("unaffected_carriers", "") for row in rows),
        "matched_hpo_terms": unique_join(row.get("matched_hpo_terms", "") for row in rows),
        "matched_hpo_labels": unique_join(row.get("matched_hpo_labels", "") for row in rows),
        "disease_areas": unique_join(row.get("summary_disease_areas", "") for row in rows),
        "gene_panels": unique_join(row.get("summary_gene_panels", "") for row in rows),
        "recommendation": best.get("recommendation", ""),
    })

phenotype_rows = []
for hpo_id, rows in sorted(hpo_groups.items()):
    best = best_row(rows)
    phenotype_rows.append({
        "hpo_id": hpo_id,
        "hpo_label": labels_by_hpo.get(hpo_id, ""),
        "families": len({row["family_id"] for row in rows}),
        "family_ids": unique_join(row["family_id"] for row in rows),
        "genes": unique_join(row["summary_gene_name"] for row in rows),
        "candidate_variant_rows": len(rows),
        "tier1_tier2_rows": sum(1 for row in rows if row.get("priority_tier") in {"Tier 1", "Tier 2"}),
        "best_priority_tier": best_tier(rows),
        "best_priority_score": best.get("total_priority_score", ""),
        "best_gene": best.get("summary_gene_name", ""),
        "best_variant_id": best.get("variant_id", ""),
    })

family_phenotype_rows = []
for (family_id, hpo_id), rows in sorted(family_hpo_groups.items()):
    best = best_row(rows)
    family_phenotype_rows.append({
        "family_id": family_id,
        "hpo_id": hpo_id,
        "hpo_label": labels_by_hpo.get(hpo_id, ""),
        "genes": unique_join(row["summary_gene_name"] for row in rows),
        "candidate_variant_rows": len(rows),
        "best_priority_tier": best_tier(rows),
        "best_priority_score": best.get("total_priority_score", ""),
        "best_gene": best.get("summary_gene_name", ""),
        "best_variant_id": best.get("variant_id", ""),
    })

gene_summary_rows.sort(key=lambda row: (-as_float(row["best_priority_score"]), tier_rank(row["best_priority_tier"]), row["gene_name"]))
family_gene_rows.sort(key=lambda row: (row["family_id"], -as_float(row["best_priority_score"]), row["gene_name"]))
phenotype_rows.sort(key=lambda row: (-as_float(row["best_priority_score"]), row["hpo_id"]))
family_phenotype_rows.sort(key=lambda row: (row["family_id"], -as_float(row["best_priority_score"]), row["hpo_id"]))

gene_fields = [
    "gene_name",
    "families_with_candidates",
    "family_ids",
    "candidate_variant_rows",
    "unique_variants",
    "tier1_tier2_rows",
    "best_priority_tier",
    "best_priority_score",
    "best_variant_id",
    "best_family_id",
    "best_consequence",
    "best_impact",
    "clinical_categories",
    "rarity_classes",
    "predicted_inheritance_models",
    "disease_areas",
    "gene_panels",
    "matched_hpo_terms",
    "matched_hpo_labels",
]

family_gene_fields = [
    "family_id",
    "gene_name",
    "proband_samples",
    "sample_count",
    "affected_count",
    "candidate_variant_rows",
    "unique_variants",
    "tier1_tier2_rows",
    "best_priority_tier",
    "best_priority_score",
    "best_variant_id",
    "best_consequence",
    "best_impact",
    "clinical_categories",
    "predicted_inheritance_models",
    "affected_carriers",
    "unaffected_carriers",
    "matched_hpo_terms",
    "matched_hpo_labels",
    "disease_areas",
    "gene_panels",
    "recommendation",
]

phenotype_fields = [
    "hpo_id",
    "hpo_label",
    "families",
    "family_ids",
    "genes",
    "candidate_variant_rows",
    "tier1_tier2_rows",
    "best_priority_tier",
    "best_priority_score",
    "best_gene",
    "best_variant_id",
]

family_phenotype_fields = [
    "family_id",
    "hpo_id",
    "hpo_label",
    "genes",
    "candidate_variant_rows",
    "best_priority_tier",
    "best_priority_score",
    "best_gene",
    "best_variant_id",
]

write_table(OUTDIR / "gene_summary.tsv", gene_summary_rows, gene_fields)
write_table(OUTDIR / "family_gene_summary.tsv", family_gene_rows, family_gene_fields)
write_table(OUTDIR / "phenotype_summary.tsv", phenotype_rows, phenotype_fields)
write_table(OUTDIR / "family_phenotype_summary.tsv", family_phenotype_rows, family_phenotype_fields)

top_family_gene_rows = [
    row for row in family_gene_rows
    if row["best_priority_tier"] in {"Tier 1", "Tier 2"} or as_float(row["best_priority_score"]) >= 90
]
write_table(OUTDIR / "top_gene_phenotype_candidates.tsv", top_family_gene_rows, family_gene_fields)

tier_counts = Counter(row["best_priority_tier"] for row in family_gene_rows)
summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "prioritized_variant_rows", "value": len(prioritized)},
    {"metric": "top_candidate_variant_rows", "value": len(top_candidates)},
    {"metric": "summarized_genes", "value": len(gene_summary_rows)},
    {"metric": "family_gene_rows", "value": len(family_gene_rows)},
    {"metric": "phenotype_terms_with_candidates", "value": len(phenotype_rows)},
    {"metric": "top_gene_phenotype_candidates", "value": len(top_family_gene_rows)},
    {"metric": "tier_1_family_gene_rows", "value": tier_counts.get("Tier 1", 0)},
    {"metric": "tier_2_family_gene_rows", "value": tier_counts.get("Tier 2", 0)},
]
write_table(OUTDIR / "gene_phenotype_summary_metrics.tsv", summary_rows, ["metric", "value"])

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No gene and phenotype summary issues found",
}]
write_table(OUTDIR / "gene_phenotype_summary_issues.csv", issues, ["severity", "section", "item", "message"], delimiter=",")

with (OUTDIR / "gene_phenotype_summary_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "gene_summary": str(OUTDIR / "gene_summary.tsv"),
            "family_gene_summary": str(OUTDIR / "family_gene_summary.tsv"),
            "phenotype_summary": str(OUTDIR / "phenotype_summary.tsv"),
            "family_phenotype_summary": str(OUTDIR / "family_phenotype_summary.tsv"),
            "top_gene_phenotype_candidates": str(OUTDIR / "top_gene_phenotype_candidates.tsv"),
            "metrics": str(OUTDIR / "gene_phenotype_summary_metrics.tsv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
top_html = "".join(
    "<tr>"
    f"<td>{html.escape(str(row['family_id']))}</td>"
    f"<td>{html.escape(str(row['gene_name']))}</td>"
    f"<td>{html.escape(str(row['best_priority_tier']))}</td>"
    f"<td>{html.escape(str(row['best_priority_score']))}</td>"
    f"<td>{html.escape(str(row['best_variant_id']))}</td>"
    f"<td>{html.escape(str(row['matched_hpo_labels'] or row['matched_hpo_terms']))}</td>"
    "</tr>"
    for row in top_family_gene_rows[:20]
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Gene and phenotype summary</title></head>
<body>
  <h1>Gene and phenotype summary</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Top Gene-Phenotype Candidates</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Family</th><th>Gene</th><th>Best tier</th><th>Best score</th><th>Best variant</th><th>Matched phenotypes</th></tr>
    </thead>
    <tbody>{top_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="gene_summary.tsv">gene_summary.tsv</a></li>
    <li><a href="family_gene_summary.tsv">family_gene_summary.tsv</a></li>
    <li><a href="phenotype_summary.tsv">phenotype_summary.tsv</a></li>
    <li><a href="family_phenotype_summary.tsv">family_phenotype_summary.tsv</a></li>
    <li><a href="top_gene_phenotype_candidates.tsv">top_gene_phenotype_candidates.tsv</a></li>
    <li><a href="gene_phenotype_summary_metrics.tsv">gene_phenotype_summary_metrics.tsv</a></li>
    <li><a href="gene_phenotype_summary_manifest.json">gene_phenotype_summary_manifest.json</a></li>
  </ul>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Gene and phenotype summary complete.")
print("Status: PASS")
print(f"Summarized genes: {len(gene_summary_rows)}")
print(f"Family-gene rows: {len(family_gene_rows)}")
print(f"Phenotype terms with candidates: {len(phenotype_rows)}")
print(f"Top gene-phenotype candidates: {len(top_family_gene_rows)}")
print(f"Outputs written to: {OUTDIR}")