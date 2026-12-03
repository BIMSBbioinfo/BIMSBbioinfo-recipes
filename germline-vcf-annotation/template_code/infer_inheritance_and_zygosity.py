#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("infer_inheritance_and_zygosity")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULTS = {
    "ANNOTATED_VARIANTS": "add_population_and_clinical_annotations/population_clinical_annotated_variants.tsv",
    "GENOTYPE_CALLS": "normalize_and_split_variants/genotype_calls.tsv",
    "SAMPLE_METADATA": "prepare_family_and_phenotype_metadata/prepared_sample_metadata.tsv",
    "FAMILY_SUMMARY": "prepare_family_and_phenotype_metadata/family_summary.tsv",
    "INHERITANCE_MODEL_CONFIG": "prepare_family_and_phenotype_metadata/inheritance_model_config.tsv",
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

        # Do not let the recipe's raw Data Input variable SAMPLE_METADATA
        # override the prepared metadata produced by the upstream node.
        # Only explicit downstream/path-style keys are accepted here.
        override_keys = {
            "ANNOTATED_VARIANTS": ("ANNOTATED_VARIANTS", "FAMILY_VARIANT_ANNOTATIONS"),
            "GENOTYPE_CALLS": ("GENOTYPE_CALLS",),
            "SAMPLE_METADATA": ("PREPARED_SAMPLE_METADATA", "PREPARED_FAMILY_METADATA"),
            "FAMILY_SUMMARY": ("PREPARED_FAMILY_SUMMARY",),
            "INHERITANCE_MODEL_CONFIG": ("PREPARED_INHERITANCE_MODEL_CONFIG",),
        }

        for target, aliases in override_keys.items():
            for alias in aliases:
                if alias in data:
                    paths[target] = input_value(data, alias, paths[target])
                    break
    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")
        missing = sorted(set(required_columns or []) - set(reader.fieldnames))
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


def as_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def as_float(value, default=None):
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


def is_carrier(call):
    return as_int(call.get("alt_dosage")) > 0


def is_hom_alt(call):
    return call.get("zygosity") == "hom_alt" or as_int(call.get("alt_dosage")) >= 2


def is_het(call):
    return call.get("zygosity") == "het" or as_int(call.get("alt_dosage")) == 1


def is_called(call):
    return call.get("zygosity") not in {"", "missing"} and call.get("split_gt", ".") != "."


def sample_label(rows):
    return ",".join(sorted(row["sample"] for row in rows))


def mode_tokens(value):
    tokens = set()
    text = str(value or "").lower().replace("-", "_").replace(" ", "_")
    for item in text.replace(",", ";").split(";"):
        item = item.strip()
        if item:
            tokens.add(item)
    return tokens


def predicted_model_match(predicted_models, disease_mode_text):
    disease_modes = mode_tokens(disease_mode_text)
    if not disease_modes:
        return "unknown"

    mapping = {
        "de_novo": {"de_novo", "autosomal_dominant"},
        "dominant_like": {"autosomal_dominant", "dominant"},
        "recessive_homozygous": {"autosomal_recessive", "recessive"},
        "compound_heterozygous_possible": {"autosomal_recessive", "recessive", "compound_heterozygous"},
        "x_linked_like": {"x_linked", "x_linked_dominant", "x_linked_recessive"},
    }

    for model in predicted_models:
        if mapping.get(model, set()) & disease_modes:
            return "yes"
    return "no"


def inheritance_score(models, affected_carriers, unaffected_carriers, clinical_category, rarity_class, impact):
    score = 0
    if affected_carriers:
        score += 20
    if unaffected_carriers:
        score -= 8 * len(unaffected_carriers)
    if "de_novo" in models:
        score += 35
    if "recessive_homozygous" in models:
        score += 28
    if "compound_heterozygous_possible" in models:
        score += 22
    if "dominant_like" in models:
        score += 18
    if "x_linked_like" in models:
        score += 18

    if "pathogenic" in clinical_category:
        score += 25
    elif "vus" in clinical_category:
        score += 5

    if rarity_class in {"absent_from_frequency_resources", "ultra_rare"}:
        score += 15
    elif rarity_class in {"very_rare", "rare"}:
        score += 10
    elif rarity_class in {"common", "low_frequency"}:
        score -= 15

    if impact == "HIGH":
        score += 20
    elif impact == "MODERATE":
        score += 10
    elif impact == "LOW":
        score -= 4

    return max(0, score)


paths = resolve_paths()

variants = read_table(
    paths["ANNOTATED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "gene_name", "impact", "clinical_category", "rarity_class"],
)
genotypes = read_table(
    paths["GENOTYPE_CALLS"],
    ["variant_id", "sample", "split_gt", "alt_dosage", "is_carrier", "zygosity"],
)
samples = read_table(
    paths["SAMPLE_METADATA"],
    ["sample", "family_id", "role", "affected_status", "sex", "father", "mother"],
)
family_summary = read_table(paths["FAMILY_SUMMARY"], ["family_id"],)
model_config = read_table(paths["INHERITANCE_MODEL_CONFIG"], ["family_id", "inheritance_model", "enabled"])

sample_by_id = {row["sample"]: row for row in samples}
families = sorted({row["family_id"] for row in samples})
family_members = defaultdict(list)
for row in samples:
    family_members[row["family_id"]].append(row)

configured_models = defaultdict(set)
for row in model_config:
    if str(row.get("enabled", "")).lower() == "yes":
        configured_models[row["family_id"]].add(row["inheritance_model"])

variant_by_id = {row["variant_id"]: row for row in variants}
genotypes_by_variant = defaultdict(dict)
for row in genotypes:
    if row["sample"] in sample_by_id:
        genotypes_by_variant[row["variant_id"]][row["sample"]] = row

enriched_genotype_rows = []
family_variant_rows = []
compound_rows = []
issues = []

for variant in variants:
    variant_id = variant["variant_id"]
    chrom = variant.get("chrom", "")
    calls = genotypes_by_variant.get(variant_id, {})

    for sample, sample_info in sample_by_id.items():
        call = calls.get(sample, {
            "variant_id": variant_id,
            "sample": sample,
            "split_gt": ".",
            "alt_dosage": "0",
            "is_carrier": "no",
            "zygosity": "missing",
            "depth": "",
            "genotype_quality": "",
        })
        enriched_genotype_rows.append({
            "variant_id": variant_id,
            "sample": sample,
            "family_id": sample_info["family_id"],
            "role": sample_info.get("role", ""),
            "affected_status": sample_info.get("affected_status", ""),
            "sex": sample_info.get("sex", ""),
            "father": sample_info.get("father", ""),
            "mother": sample_info.get("mother", ""),
            "split_gt": call.get("split_gt", "."),
            "alt_dosage": call.get("alt_dosage", "0"),
            "is_carrier": "yes" if is_carrier(call) else "no",
            "zygosity": call.get("zygosity", "missing"),
            "depth": call.get("depth", ""),
            "genotype_quality": call.get("genotype_quality", ""),
        })

    for family_id in families:
        members = family_members[family_id]
        member_calls = []
        missing_members = []
        for member in members:
            call = calls.get(member["sample"])
            if call is None:
                missing_members.append(member["sample"])
                continue
            member_calls.append({**call, **member})

        affected = [row for row in member_calls if row.get("affected_status") == "affected"]
        unaffected = [row for row in member_calls if row.get("affected_status") == "unaffected"]
        affected_carriers = [row for row in affected if is_carrier(row)]
        unaffected_carriers = [row for row in unaffected if is_carrier(row)]
        affected_hom_alt = [row for row in affected if is_hom_alt(row)]
        affected_het = [row for row in affected if is_het(row)]

        de_novo_samples = []
        recessive_samples = []
        x_linked_samples = []
        dominant_samples = []

        for affected_sample in affected:
            if not is_carrier(affected_sample):
                continue

            father_id = affected_sample.get("father", "0")
            mother_id = affected_sample.get("mother", "0")
            father_call = calls.get(father_id)
            mother_call = calls.get(mother_id)

            parents_available = father_call is not None and mother_call is not None
            father_noncarrier = father_call is not None and is_called(father_call) and not is_carrier(father_call)
            mother_noncarrier = mother_call is not None and is_called(mother_call) and not is_carrier(mother_call)
            father_carrier = father_call is not None and is_carrier(father_call)
            mother_carrier = mother_call is not None and is_carrier(mother_call)

            if parents_available and father_noncarrier and mother_noncarrier:
                de_novo_samples.append(affected_sample["sample"])

            if is_hom_alt(affected_sample):
                if not parents_available or father_carrier or mother_carrier:
                    recessive_samples.append(affected_sample["sample"])

            if chrom.upper() in {"CHRX", "X", "CHR X"} or chrom == "chrX":
                if affected_sample.get("sex") == "male" and is_carrier(affected_sample):
                    if father_noncarrier or mother_carrier or mother_noncarrier:
                        x_linked_samples.append(affected_sample["sample"])

            if is_carrier(affected_sample):
                dominant_samples.append(affected_sample["sample"])

        predicted_models = []
        evidence_notes = []

        if de_novo_samples:
            predicted_models.append("de_novo")
            evidence_notes.append("affected carrier absent from both called parents")

        if affected_hom_alt:
            predicted_models.append("recessive_homozygous")
            evidence_notes.append("affected sample homozygous alternate")

        if dominant_samples and not unaffected_carriers:
            predicted_models.append("dominant_like")
            evidence_notes.append("affected carrier with no unaffected carriers in family")
        elif dominant_samples:
            evidence_notes.append("affected carrier present, but unaffected carriers also observed")

        if x_linked_samples:
            predicted_models.append("x_linked_like")
            evidence_notes.append("X-linked compatible affected carrier pattern")

        if missing_members:
            evidence_notes.append("missing genotype calls for: " + ",".join(sorted(missing_members)))

        if not predicted_models and affected_carriers:
            predicted_models.append("carrier_in_affected")
            evidence_notes.append("variant carried by affected sample without a specific inheritance pattern")

        if not affected_carriers:
            evidence_notes.append("no affected carriers in this family")

        score = inheritance_score(
            predicted_models,
            affected_carriers,
            unaffected_carriers,
            variant.get("clinical_category", ""),
            variant.get("rarity_class", ""),
            variant.get("impact", ""),
        )

        family_variant_rows.append({
            **variant,
            "family_id": family_id,
            "configured_inheritance_models": ";".join(sorted(configured_models.get(family_id, []))),
            "predicted_inheritance_models": ";".join(predicted_models),
            "model_matches_gene_disease_mode": predicted_model_match(predicted_models, variant.get("mode_of_inheritance", "")),
            "segregation_score": score,
            "affected_sample_count": len(affected),
            "unaffected_sample_count": len(unaffected),
            "affected_carrier_count": len(affected_carriers),
            "unaffected_carrier_count": len(unaffected_carriers),
            "affected_hom_alt_count": len(affected_hom_alt),
            "affected_het_count": len(affected_het),
            "affected_carriers": sample_label(affected_carriers),
            "unaffected_carriers": sample_label(unaffected_carriers),
            "de_novo_samples": ",".join(sorted(de_novo_samples)),
            "recessive_homozygous_samples": ",".join(sorted(recessive_samples)),
            "x_linked_samples": ",".join(sorted(x_linked_samples)),
            "inheritance_evidence": "; ".join(evidence_notes),
        })

compound_groups = defaultdict(list)
for row in family_variant_rows:
    if row.get("affected_het_count", 0) and row.get("gene_name"):
        for gene in split_values(row["gene_name"]):
            compound_groups[(row["family_id"], gene)].append(row)

for (family_id, gene), rows in sorted(compound_groups.items()):
    if len(rows) < 2:
        continue

    affected_carrier_sets = [set(split_values(row.get("affected_carriers", ""))) for row in rows]
    shared_affected = set.intersection(*affected_carrier_sets) if affected_carrier_sets else set()
    if not shared_affected:
        continue

    variant_ids = [row["variant_id"] for row in rows]
    scores = [as_float(row.get("segregation_score"), 0) or 0 for row in rows]

    compound_rows.append({
        "family_id": family_id,
        "gene_name": gene,
        "variant_count": len(rows),
        "variant_ids": ";".join(variant_ids),
        "shared_affected_carriers": ",".join(sorted(shared_affected)),
        "max_component_score": max(scores) if scores else 0,
        "mean_component_score": round(sum(scores) / len(scores), 3) if scores else 0,
        "candidate_model": "compound_heterozygous_possible",
    })

compound_lookup = {(row["family_id"], row["gene_name"]) for row in compound_rows}
for row in family_variant_rows:
    genes = split_values(row.get("gene_name", ""))
    if any((row["family_id"], gene) in compound_lookup for gene in genes):
        models = split_values(row.get("predicted_inheritance_models", ""))
        if "compound_heterozygous_possible" not in models:
            models.append("compound_heterozygous_possible")
        row["predicted_inheritance_models"] = ";".join(models)
        row["inheritance_evidence"] = (row["inheritance_evidence"] + "; possible compound heterozygous gene-level partner").strip("; ")
        row["segregation_score"] = as_int(row["segregation_score"]) + 12

genotype_fields = [
    "variant_id",
    "sample",
    "family_id",
    "role",
    "affected_status",
    "sex",
    "father",
    "mother",
    "split_gt",
    "alt_dosage",
    "is_carrier",
    "zygosity",
    "depth",
    "genotype_quality",
]

family_variant_fields = list(variants[0].keys()) + [
    "family_id",
    "configured_inheritance_models",
    "predicted_inheritance_models",
    "model_matches_gene_disease_mode",
    "segregation_score",
    "affected_sample_count",
    "unaffected_sample_count",
    "affected_carrier_count",
    "unaffected_carrier_count",
    "affected_hom_alt_count",
    "affected_het_count",
    "affected_carriers",
    "unaffected_carriers",
    "de_novo_samples",
    "recessive_homozygous_samples",
    "x_linked_samples",
    "inheritance_evidence",
]

write_table(OUTDIR / "sample_zygosity_annotations.tsv", enriched_genotype_rows, genotype_fields)
write_table(OUTDIR / "family_variant_inheritance.tsv", family_variant_rows, family_variant_fields)
write_table(
    OUTDIR / "compound_heterozygous_candidates.tsv",
    compound_rows,
    [
        "family_id",
        "gene_name",
        "variant_count",
        "variant_ids",
        "shared_affected_carriers",
        "max_component_score",
        "mean_component_score",
        "candidate_model",
    ],
)

model_counts = Counter()
for row in family_variant_rows:
    models = split_values(row.get("predicted_inheritance_models", ""))
    if not models:
        model_counts["none"] += 1
    for model in models:
        model_counts[model] += 1

family_counts = Counter(row["family_id"] for row in family_variant_rows if as_int(row.get("affected_carrier_count")) > 0)

write_table(
    OUTDIR / "inheritance_model_summary.tsv",
    [{"inheritance_model": key, "family_variant_count": value} for key, value in sorted(model_counts.items())],
    ["inheritance_model", "family_variant_count"],
)
write_table(
    OUTDIR / "family_inheritance_summary.tsv",
    [{"family_id": key, "variants_with_affected_carriers": value} for key, value in sorted(family_counts.items())],
    ["family_id", "variants_with_affected_carriers"],
)

if not issues:
    issues = [{
        "severity": "PASS",
        "section": "ALL",
        "item": "",
        "message": "No inheritance or zygosity inference issues found",
    }]

write_table(
    OUTDIR / "inheritance_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

status = "FAIL" if any(row["severity"] == "ERROR" for row in issues) else (
    "WARNING" if any(row["severity"] == "WARNING" for row in issues) else "PASS"
)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "variants", "value": len(variants)},
    {"metric": "families", "value": len(families)},
    {"metric": "sample_zygosity_rows", "value": len(enriched_genotype_rows)},
    {"metric": "family_variant_rows", "value": len(family_variant_rows)},
    {"metric": "family_variants_with_affected_carriers", "value": sum(1 for row in family_variant_rows if as_int(row.get("affected_carrier_count")) > 0)},
    {"metric": "compound_heterozygous_candidate_genes", "value": len(compound_rows)},
    {"metric": "max_segregation_score", "value": max([as_int(row.get("segregation_score")) for row in family_variant_rows] + [0])},
]
write_table(OUTDIR / "inheritance_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "inheritance_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "sample_zygosity_annotations": str(OUTDIR / "sample_zygosity_annotations.tsv"),
            "family_variant_inheritance": str(OUTDIR / "family_variant_inheritance.tsv"),
            "compound_heterozygous_candidates": str(OUTDIR / "compound_heterozygous_candidates.tsv"),
            "inheritance_model_summary": str(OUTDIR / "inheritance_model_summary.tsv"),
            "family_inheritance_summary": str(OUTDIR / "family_inheritance_summary.tsv"),
            "inheritance_summary": str(OUTDIR / "inheritance_summary.tsv"),
            "issues": str(OUTDIR / "inheritance_issues.csv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
model_html = "".join(
    f"<tr><td>{html.escape(str(model))}</td><td>{count}</td></tr>"
    for model, count in sorted(model_counts.items())
)
issue_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['section'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issues
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Inheritance and zygosity inference</title></head>
<body>
  <h1>Inheritance and zygosity inference</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Predicted Inheritance Models</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Model</th><th>Family-variant count</th></tr></thead>
    <tbody>{model_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="sample_zygosity_annotations.tsv">sample_zygosity_annotations.tsv</a></li>
    <li><a href="family_variant_inheritance.tsv">family_variant_inheritance.tsv</a></li>
    <li><a href="compound_heterozygous_candidates.tsv">compound_heterozygous_candidates.tsv</a></li>
    <li><a href="inheritance_model_summary.tsv">inheritance_model_summary.tsv</a></li>
    <li><a href="family_inheritance_summary.tsv">family_inheritance_summary.tsv</a></li>
    <li><a href="inheritance_summary.tsv">inheritance_summary.tsv</a></li>
    <li><a href="inheritance_manifest.json">inheritance_manifest.json</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr></thead>
    <tbody>{issue_html}</tbody>
  </table>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Inheritance and zygosity inference complete.")
print(f"Status: {status}")
print(f"Variants: {len(variants)}")
print(f"Families: {len(families)}")
print(f"Family-variant rows: {len(family_variant_rows)}")
print(f"Family variants with affected carriers: {sum(1 for row in family_variant_rows if as_int(row.get('affected_carrier_count')) > 0)}")
print(f"Compound-heterozygous candidate genes: {len(compound_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Inheritance inference failed. See {OUTDIR / 'inheritance_issues.csv'}")