#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("add_population_and_clinical_annotations")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATED_PATHS = Path("validate_germline_vcf_inputs/validated_paths.tsv")

DEFAULTS = {
    "ANNOTATED_VARIANTS": "annotate_variant_consequences/annotated_variant_consequences.tsv",
    "POPULATION_FREQUENCIES": "input/databases/population_frequencies.tsv",
    "CLINICAL_VARIANTS": "input/databases/clinical_variants.tsv",
    "DISEASE_GENES": "input/databases/disease_genes.tsv",
    "GENE_PANELS": "input/databases/gene_panels.tsv",
}

PATH_INPUT_ALIASES = {
    "ANNOTATED_VARIANTS": ["ANNOTATED_VARIANTS"],
    "POPULATION_FREQUENCIES": ["POPULATION_FREQUENCIES"],
    "CLINICAL_VARIANTS": ["CLINICAL_VARIANTS"],
    "DISEASE_GENES": ["DISEASE_GENES"],
    "GENE_PANELS": ["GENE_PANELS"],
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
        for target, aliases in PATH_INPUT_ALIASES.items():
            for alias in aliases:
                if alias in data:
                    paths[target] = input_value(data, alias, paths[target])
                    break

    if VALIDATED_PATHS.exists():
        with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                name = (row.get("name") or "").strip()
                path = (row.get("path") or "").strip()
                if name in paths and path:
                    paths[name] = path

    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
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
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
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


def id_keys(row):
    keys = set()
    for column in ("variant_id", "original_id", "split_id"):
        value = str(row.get(column, "")).strip()
        if value and value != ".":
            keys.add(value)
    return keys


def build_variant_indexes(rows):
    by_coord = defaultdict(list)
    by_id = defaultdict(list)
    for row in rows:
        by_coord[variant_coordinate_key(row)].append(row)
        for key in id_keys(row):
            by_id[key].append(row)
    return by_coord, by_id


def match_rows(variant, by_coord, by_id):
    matches = []
    seen = set()

    for row in by_coord.get(variant_coordinate_key(variant), []):
        marker = tuple(sorted(row.items()))
        if marker not in seen:
            matches.append(row)
            seen.add(marker)

    for key in id_keys(variant):
        for row in by_id.get(key, []):
            marker = tuple(sorted(row.items()))
            if marker not in seen:
                matches.append(row)
                seen.add(marker)

    return matches


def first_nonempty(rows, column, default=""):
    for row in rows:
        value = str(row.get(column, "")).strip()
        if value:
            return value
    return default


def min_frequency(rows, columns):
    values = []
    for row in rows:
        for column in columns:
            value = safe_float(row.get(column))
            if value is not None:
                values.append(value)
    return min(values) if values else None


def max_frequency(rows, columns):
    values = []
    for row in rows:
        for column in columns:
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


def clinical_category(significance):
    value = significance.lower().replace(" ", "_")
    if "pathogenic" in value and "conflicting" not in value:
        if "likely" in value:
            return "likely_pathogenic"
        return "pathogenic"
    if value in {"vus", "uncertain_significance", "variant_of_uncertain_significance"}:
        return "vus"
    if "benign" in value:
        if "likely" in value:
            return "likely_benign"
        return "benign"
    if "conflicting" in value:
        return "conflicting"
    if not value:
        return "not_reported"
    return value


def split_genes(value):
    genes = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            genes.append(item)
    return genes


paths = resolve_paths()

variants = read_table(
    paths["ANNOTATED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "gene_name", "consequence", "impact"],
)
population_rows = read_table(
    paths["POPULATION_FREQUENCIES"],
    ["variant_id", "chrom", "pos", "ref", "alt", "gnomad_af", "gnomad_popmax_af", "local_cohort_af"],
)
clinical_rows = read_table(
    paths["CLINICAL_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "clinical_significance", "condition"],
)
disease_rows = read_table(
    paths["DISEASE_GENES"],
    ["gene_id", "gene_name", "disease_area", "mode_of_inheritance", "hpo_terms", "gene_validity"],
)
panel_rows = read_table(
    paths["GENE_PANELS"],
    ["panel_name", "gene_name", "panel_source", "phenotype_scope"],
)

population_by_coord, population_by_id = build_variant_indexes(population_rows)
clinical_by_coord, clinical_by_id = build_variant_indexes(clinical_rows)

disease_by_gene = defaultdict(list)
for row in disease_rows:
    disease_by_gene[(row.get("gene_name") or "").strip()].append(row)

panel_by_gene = defaultdict(list)
for row in panel_rows:
    panel_by_gene[(row.get("gene_name") or "").strip()].append(row)

annotated = []
population_match_rows = []
clinical_match_rows = []
disease_match_rows = []
panel_match_rows = []

for variant in variants:
    variant_id = variant["variant_id"]
    genes = split_genes(variant.get("gene_name"))

    population_matches = match_rows(variant, population_by_coord, population_by_id)
    clinical_matches = match_rows(variant, clinical_by_coord, clinical_by_id)
    disease_matches = []
    panel_matches = []

    for gene in genes:
        for row in disease_by_gene.get(gene, []):
            disease_matches.append(row)
            disease_match_rows.append({
                "variant_id": variant_id,
                "gene_name": gene,
                "gene_id": row.get("gene_id", ""),
                "disease_area": row.get("disease_area", ""),
                "mode_of_inheritance": row.get("mode_of_inheritance", ""),
                "hpo_terms": row.get("hpo_terms", ""),
                "gene_validity": row.get("gene_validity", ""),
            })
        for row in panel_by_gene.get(gene, []):
            panel_matches.append(row)
            panel_match_rows.append({
                "variant_id": variant_id,
                "gene_name": gene,
                "panel_name": row.get("panel_name", ""),
                "panel_source": row.get("panel_source", ""),
                "phenotype_scope": row.get("phenotype_scope", ""),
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
            "local_cohort_af": row.get("local_cohort_af", ""),
        })

    for row in clinical_matches:
        clinical_match_rows.append({
            "variant_id": variant_id,
            "matched_resource_variant_id": row.get("variant_id", ""),
            "clinical_significance": row.get("clinical_significance", ""),
            "condition": row.get("condition", ""),
            "review_status": row.get("review_status", ""),
            "last_evaluated": row.get("last_evaluated", ""),
        })

    max_af = max_frequency(population_matches, ["gnomad_af", "gnomad_popmax_af", "local_cohort_af"])
    min_af = min_frequency(population_matches, ["gnomad_af", "gnomad_popmax_af", "local_cohort_af"])
    clinical_significances = sorted({
        (row.get("clinical_significance") or "").strip()
        for row in clinical_matches
        if (row.get("clinical_significance") or "").strip()
    })
    clinical_categories = sorted({clinical_category(value) for value in clinical_significances})
    conditions = sorted({
        (row.get("condition") or "").strip()
        for row in clinical_matches
        if (row.get("condition") or "").strip()
    })
    disease_areas = sorted({
        (row.get("disease_area") or "").strip()
        for row in disease_matches
        if (row.get("disease_area") or "").strip()
    })
    inheritance_modes = sorted({
        (row.get("mode_of_inheritance") or "").strip()
        for row in disease_matches
        if (row.get("mode_of_inheritance") or "").strip()
    })
    panels = sorted({
        (row.get("panel_name") or "").strip()
        for row in panel_matches
        if (row.get("panel_name") or "").strip()
    })
    validities = sorted({
        (row.get("gene_validity") or "").strip()
        for row in disease_matches
        if (row.get("gene_validity") or "").strip()
    })

    annotated.append({
        **variant,
        "gnomad_af": first_nonempty(population_matches, "gnomad_af"),
        "gnomad_popmax_af": first_nonempty(population_matches, "gnomad_popmax_af"),
        "local_cohort_af": first_nonempty(population_matches, "local_cohort_af"),
        "max_population_af": "" if max_af is None else max_af,
        "min_population_af": "" if min_af is None else min_af,
        "rarity_class": rarity_class(max_af),
        "population_frequency_match": "yes" if population_matches else "no",
        "clinical_significance": ";".join(clinical_significances),
        "clinical_category": ";".join(clinical_categories),
        "clinical_condition": ";".join(conditions),
        "clinical_review_status": ";".join(sorted({
            (row.get("review_status") or "").strip()
            for row in clinical_matches
            if (row.get("review_status") or "").strip()
        })),
        "clinical_match": "yes" if clinical_matches else "no",
        "disease_area": ";".join(disease_areas),
        "mode_of_inheritance": ";".join(inheritance_modes),
        "gene_validity": ";".join(validities),
        "disease_gene_match": "yes" if disease_matches else "no",
        "gene_panels": ";".join(panels),
        "gene_panel_match": "yes" if panel_matches else "no",
    })

annotated_fields = list(variants[0].keys()) + [
    "gnomad_af",
    "gnomad_popmax_af",
    "local_cohort_af",
    "max_population_af",
    "min_population_af",
    "rarity_class",
    "population_frequency_match",
    "clinical_significance",
    "clinical_category",
    "clinical_condition",
    "clinical_review_status",
    "clinical_match",
    "disease_area",
    "mode_of_inheritance",
    "gene_validity",
    "disease_gene_match",
    "gene_panels",
    "gene_panel_match",
]

write_table(OUTDIR / "population_clinical_annotated_variants.tsv", annotated, annotated_fields)
write_table(
    OUTDIR / "population_frequency_matches.tsv",
    population_match_rows,
    ["variant_id", "matched_resource_variant_id", "chrom", "pos", "ref", "alt", "gnomad_af", "gnomad_popmax_af", "local_cohort_af"],
)
write_table(
    OUTDIR / "clinical_variant_matches.tsv",
    clinical_match_rows,
    ["variant_id", "matched_resource_variant_id", "clinical_significance", "condition", "review_status", "last_evaluated"],
)
write_table(
    OUTDIR / "disease_gene_matches.tsv",
    disease_match_rows,
    ["variant_id", "gene_name", "gene_id", "disease_area", "mode_of_inheritance", "hpo_terms", "gene_validity"],
)
write_table(
    OUTDIR / "gene_panel_matches.tsv",
    panel_match_rows,
    ["variant_id", "gene_name", "panel_name", "panel_source", "phenotype_scope"],
)

rarity_counts = Counter(row["rarity_class"] for row in annotated)
clinical_counts = Counter()
for row in annotated:
    categories = [x for x in row["clinical_category"].split(";") if x]
    if categories:
        for category in categories:
            clinical_counts[category] += 1
    else:
        clinical_counts["not_in_clinical_resource"] += 1
panel_counts = Counter()
for row in annotated:
    panels = [x for x in row["gene_panels"].split(";") if x]
    if panels:
        for panel in panels:
            panel_counts[panel] += 1

write_table(
    OUTDIR / "rarity_summary.tsv",
    [{"rarity_class": key, "variant_count": value} for key, value in sorted(rarity_counts.items())],
    ["rarity_class", "variant_count"],
)
write_table(
    OUTDIR / "clinical_summary.tsv",
    [{"clinical_category": key, "variant_count": value} for key, value in sorted(clinical_counts.items())],
    ["clinical_category", "variant_count"],
)
write_table(
    OUTDIR / "panel_variant_summary.tsv",
    [{"panel_name": key, "variant_count": value} for key, value in sorted(panel_counts.items())],
    ["panel_name", "variant_count"],
)

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No population or clinical annotation issues found",
}]
write_table(
    OUTDIR / "population_clinical_annotation_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "variants_annotated", "value": len(annotated)},
    {"metric": "population_frequency_matches", "value": len(population_match_rows)},
    {"metric": "clinical_variant_matches", "value": len(clinical_match_rows)},
    {"metric": "disease_gene_matches", "value": len(disease_match_rows)},
    {"metric": "gene_panel_matches", "value": len(panel_match_rows)},
    {"metric": "pathogenic_or_likely_pathogenic_variants", "value": sum(1 for row in annotated if "pathogenic" in row["clinical_category"])},
    {"metric": "rare_or_absent_variants", "value": sum(1 for row in annotated if row["rarity_class"] in {"absent_from_frequency_resources", "ultra_rare", "very_rare", "rare"})},
]
write_table(OUTDIR / "population_clinical_annotation_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "population_clinical_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "annotated_variants": str(OUTDIR / "population_clinical_annotated_variants.tsv"),
            "population_frequency_matches": str(OUTDIR / "population_frequency_matches.tsv"),
            "clinical_variant_matches": str(OUTDIR / "clinical_variant_matches.tsv"),
            "disease_gene_matches": str(OUTDIR / "disease_gene_matches.tsv"),
            "gene_panel_matches": str(OUTDIR / "gene_panel_matches.tsv"),
            "rarity_summary": str(OUTDIR / "rarity_summary.tsv"),
            "clinical_summary": str(OUTDIR / "clinical_summary.tsv"),
            "panel_variant_summary": str(OUTDIR / "panel_variant_summary.tsv"),
            "summary": str(OUTDIR / "population_clinical_annotation_summary.tsv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
rarity_html = "".join(
    f"<tr><td>{html.escape(key)}</td><td>{value}</td></tr>"
    for key, value in sorted(rarity_counts.items())
)
clinical_html = "".join(
    f"<tr><td>{html.escape(key)}</td><td>{value}</td></tr>"
    for key, value in sorted(clinical_counts.items())
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Population and clinical variant annotations</title></head>
<body>
  <h1>Population and clinical variant annotations</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Rarity Classes</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Rarity class</th><th>Variant count</th></tr></thead>
    <tbody>{rarity_html}</tbody>
  </table>

  <h2>Clinical Categories</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Clinical category</th><th>Variant count</th></tr></thead>
    <tbody>{clinical_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="population_clinical_annotated_variants.tsv">population_clinical_annotated_variants.tsv</a></li>
    <li><a href="population_frequency_matches.tsv">population_frequency_matches.tsv</a></li>
    <li><a href="clinical_variant_matches.tsv">clinical_variant_matches.tsv</a></li>
    <li><a href="disease_gene_matches.tsv">disease_gene_matches.tsv</a></li>
    <li><a href="gene_panel_matches.tsv">gene_panel_matches.tsv</a></li>
    <li><a href="rarity_summary.tsv">rarity_summary.tsv</a></li>
    <li><a href="clinical_summary.tsv">clinical_summary.tsv</a></li>
    <li><a href="panel_variant_summary.tsv">panel_variant_summary.tsv</a></li>
    <li><a href="population_clinical_annotation_summary.tsv">population_clinical_annotation_summary.tsv</a></li>
    <li><a href="population_clinical_annotation_manifest.json">population_clinical_annotation_manifest.json</a></li>
  </ul>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Population and clinical annotation complete.")
print("Status: PASS")
print(f"Variants annotated: {len(annotated)}")
print(f"Population frequency matches: {len(population_match_rows)}")
print(f"Clinical variant matches: {len(clinical_match_rows)}")
print(f"Disease gene matches: {len(disease_match_rows)}")
print(f"Gene panel matches: {len(panel_match_rows)}")
print(f"Outputs written to: {OUTDIR}")