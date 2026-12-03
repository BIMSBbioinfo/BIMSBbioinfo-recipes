#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prioritize_high_impact_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

ANNOTATED_VARIANTS = Path("build_annotated_variant_table/annotated_variants.tsv")
TABLE_MANIFEST = Path("build_annotated_variant_table/annotated_variant_table_manifest.json")
QC_MANIFEST = Path("variant_qc_summary/variant_qc_manifest.json")


IMPACT_POINTS = {
    "HIGH": 8,
    "MODERATE": 5,
    "LOW": 2,
    "MODIFIER": 0,
}

CONSEQUENCE_POINTS = {
    "frameshift_variant": 8,
    "splice_region_variant": 7,
    "inframe_insertion": 5,
    "inframe_deletion": 5,
    "coding_sequence_variant": 4,
    "cds_variant": 4,
    "exon_variant": 2,
    "non_coding_exon_variant": 2,
    "regulatory_region_variant": 2,
    "intron_variant": 0,
    "upstream_gene_variant": 0,
    "downstream_gene_variant": 0,
    "intergenic_variant": 0,
}

CLINICAL_POINTS = {
    "pathogenic": 8,
    "likely_pathogenic": 6,
    "uncertain_significance": 3,
    "vus": 3,
    "conflicting_interpretations": 3,
    "likely_benign": -2,
    "benign": -4,
}


def read_json(path):
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def norm(value):
    return str(value or "").strip()


def to_float(value, default=None):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except Exception:
        return default


def to_int(value, default=0):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(float(value))
    except Exception:
        return default


def yes(value):
    return norm(value).lower() == "yes"


def get_priority_max_af():
    input_json = Path("input.json")
    if not input_json.exists():
        return 0.01

    try:
        with input_json.open("r", encoding="utf-8") as fh:
            inputs = json.load(fh)

        value = inputs.get("PRIORITY_MAX_AF", 0.01)
        if isinstance(value, dict):
            for nested_key in ("value", "path", "input", "default"):
                if nested_key in value:
                    value = value[nested_key]
                    break

        return float(value)
    except Exception:
        return 0.01


def score_variant(row, priority_max_af):
    score = 0
    reasons = []
    penalties = []

    impact = norm(row.get("primary_impact")).upper()
    consequence = norm(row.get("primary_consequence"))
    clinical = norm(row.get("clinvar_significance")).lower()
    filter_status = norm(row.get("filter"))
    ref_match = norm(row.get("ref_fasta_match"))
    af = to_float(row.get("population_af"))
    alt_samples = to_int(row.get("samples_with_alt_count"))
    sample_count = to_int(row.get("sample_count"))
    qual = to_float(row.get("qual"))
    depth = to_float(row.get("depth"))

    impact_points = IMPACT_POINTS.get(impact, 0)
    if impact_points:
        score += impact_points
        reasons.append(f"{impact}_impact:+{impact_points}")

    consequence_points = CONSEQUENCE_POINTS.get(consequence, 0)
    if consequence_points:
        score += consequence_points
        reasons.append(f"{consequence}:+{consequence_points}")

    clinical_points = CLINICAL_POINTS.get(clinical, 0)
    if clinical_points > 0:
        score += clinical_points
        reasons.append(f"{clinical}:+{clinical_points}")
    elif clinical_points < 0:
        score += clinical_points
        penalties.append(f"{clinical}:{clinical_points}")

    if yes(row.get("priority_gene_match")):
        score += 5
        reasons.append("priority_gene:+5")

    if yes(row.get("clinically_relevant")):
        score += 3
        reasons.append("clinically_relevant:+3")

    if yes(row.get("known_variant_match")):
        score += 1
        reasons.append("known_variant:+1")

    if af is not None:
        if af <= priority_max_af:
            score += 4
            reasons.append(f"rare_af_le_{priority_max_af}:+4")
        elif af > 0.05:
            score -= 3
            penalties.append("common_af_gt_0.05:-3")

    if sample_count > 0:
        alt_fraction = alt_samples / sample_count
        if alt_samples >= 2:
            score += 2
            reasons.append("seen_in_multiple_samples:+2")
        elif alt_samples == 1:
            score += 1
            reasons.append("seen_in_one_sample:+1")

        if alt_fraction >= 0.75:
            score += 1
            reasons.append("high_sample_alt_fraction:+1")
    else:
        alt_fraction = ""

    if filter_status not in {"", ".", "PASS"}:
        score -= 4
        penalties.append(f"non_pass_filter_{filter_status}:-4")

    if ref_match == "no":
        score -= 8
        penalties.append("ref_fasta_mismatch:-8")

    if qual is not None and qual < 30:
        score -= 2
        penalties.append("low_qual_lt_30:-2")

    if depth is not None and depth < 10:
        score -= 2
        penalties.append("low_depth_lt_10:-2")

    return score, reasons, penalties, alt_fraction


def assign_tier(row, score):
    impact = norm(row.get("primary_impact")).upper()
    clinical = norm(row.get("clinvar_significance")).lower()

    if score >= 18 or clinical in {"pathogenic", "likely_pathogenic"}:
        return "tier_1_high_priority"

    if score >= 12 or impact == "HIGH":
        return "tier_2_candidate"

    if score >= 7:
        return "tier_3_review"

    return "tier_4_low_priority"


def compact_row(row, score, tier, reasons, penalties, alt_fraction):
    output = dict(row)
    output["review_tier"] = tier
    output["review_score"] = score
    output["review_reasons"] = ";".join(reasons)
    output["review_penalties"] = ";".join(penalties)
    output["alt_sample_fraction"] = alt_fraction
    return output


table_manifest = read_json(TABLE_MANIFEST)
qc_manifest = read_json(QC_MANIFEST)

if table_manifest.get("status") == "ERROR":
    raise SystemExit("Build Annotated Variant Table reported ERROR. Fix that node before prioritization.")

if qc_manifest.get("status") == "ERROR":
    raise SystemExit("Variant QC Summary reported ERROR. Fix that node before prioritization.")

if not ANNOTATED_VARIANTS.exists():
    raise SystemExit(f"Annotated variant table does not exist: {ANNOTATED_VARIANTS}")

variants = read_tsv(ANNOTATED_VARIANTS)

if not variants:
    raise SystemExit("Annotated variant table contains no rows.")

priority_max_af = get_priority_max_af()

ranked_rows = []

for row in variants:
    score, reasons, penalties, alt_fraction = score_variant(row, priority_max_af)
    tier = assign_tier(row, score)
    ranked_rows.append(compact_row(row, score, tier, reasons, penalties, alt_fraction))

ranked_rows.sort(
    key=lambda row: (
        -to_int(row.get("review_score")),
        row.get("review_tier", ""),
        row.get("chrom", ""),
        to_int(row.get("pos")),
        row.get("alt", "")
    )
)

base_fields = list(ranked_rows[0].keys())
front_fields = [
    "review_tier",
    "review_score",
    "review_reasons",
    "review_penalties",
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene_name",
    "primary_consequence",
    "primary_impact",
    "clinvar_significance",
    "population_af",
    "priority_gene_match",
    "known_variant_match",
    "filter",
    "qual",
    "depth",
    "samples_with_alt_count",
    "sample_count",
    "alt_sample_fraction"
]

fieldnames = front_fields + [field for field in base_fields if field not in front_fields]

write_tsv(
    OUTDIR / "ranked_variants.tsv",
    ranked_rows,
    fieldnames
)

tier_1 = [row for row in ranked_rows if row["review_tier"] == "tier_1_high_priority"]
tier_2 = [row for row in ranked_rows if row["review_tier"] == "tier_2_candidate"]
tier_3 = [row for row in ranked_rows if row["review_tier"] == "tier_3_review"]
tier_4 = [row for row in ranked_rows if row["review_tier"] == "tier_4_low_priority"]

high_confidence = [
    row for row in ranked_rows
    if row["review_tier"] in {"tier_1_high_priority", "tier_2_candidate"}
]

write_tsv(
    OUTDIR / "high_confidence_variants.tsv",
    high_confidence,
    fieldnames
)

write_tsv(
    OUTDIR / "tier_1_high_priority_variants.tsv",
    tier_1,
    fieldnames
)

write_tsv(
    OUTDIR / "tier_2_candidate_variants.tsv",
    tier_2,
    fieldnames
)

write_tsv(
    OUTDIR / "tier_3_review_variants.tsv",
    tier_3,
    fieldnames
)

write_tsv(
    OUTDIR / "tier_4_low_priority_variants.tsv",
    tier_4,
    fieldnames
)

tier_summary = [
    {"review_tier": "tier_1_high_priority", "variant_count": len(tier_1)},
    {"review_tier": "tier_2_candidate", "variant_count": len(tier_2)},
    {"review_tier": "tier_3_review", "variant_count": len(tier_3)},
    {"review_tier": "tier_4_low_priority", "variant_count": len(tier_4)}
]

write_tsv(
    OUTDIR / "review_tier_summary.tsv",
    tier_summary,
    ["review_tier", "variant_count"]
)

reason_counts = {}

for row in ranked_rows:
    for reason in norm(row.get("review_reasons")).split(";"):
        if not reason:
            continue
        reason_name = reason.split(":", 1)[0]
        reason_counts[reason_name] = reason_counts.get(reason_name, 0) + 1

reason_summary = [
    {"review_reason": key, "variant_count": value}
    for key, value in sorted(reason_counts.items(), key=lambda item: (-item[1], item[0]))
]

write_tsv(
    OUTDIR / "review_reason_summary.tsv",
    reason_summary,
    ["review_reason", "variant_count"]
)

gene_counts = {}

for row in high_confidence:
    gene_name = norm(row.get("gene_name")) or norm(row.get("all_gene_names")) or "no_gene"
    gene_counts[gene_name] = gene_counts.get(gene_name, 0) + 1

gene_summary = [
    {"gene_name": key, "high_confidence_variant_count": value}
    for key, value in sorted(gene_counts.items(), key=lambda item: (-item[1], item[0]))
]

write_tsv(
    OUTDIR / "high_confidence_gene_summary.tsv",
    gene_summary,
    ["gene_name", "high_confidence_variant_count"]
)

summary_rows = [
    {"metric": "input_variants", "value": len(variants)},
    {"metric": "ranked_variants", "value": len(ranked_rows)},
    {"metric": "high_confidence_variants", "value": len(high_confidence)},
    {"metric": "tier_1_high_priority_variants", "value": len(tier_1)},
    {"metric": "tier_2_candidate_variants", "value": len(tier_2)},
    {"metric": "tier_3_review_variants", "value": len(tier_3)},
    {"metric": "tier_4_low_priority_variants", "value": len(tier_4)},
    {"metric": "priority_max_af", "value": priority_max_af}
]

write_tsv(
    OUTDIR / "prioritization_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS",
    "parameters": {
        "priority_max_af": priority_max_af
    },
    "inputs": {
        "annotated_variants": str(ANNOTATED_VARIANTS),
        "annotated_variant_table_manifest": str(TABLE_MANIFEST) if TABLE_MANIFEST.exists() else None,
        "variant_qc_manifest": str(QC_MANIFEST) if QC_MANIFEST.exists() else None
    },
    "counts": {
        "input_variants": len(variants),
        "ranked_variants": len(ranked_rows),
        "high_confidence_variants": len(high_confidence),
        "tier_1_high_priority_variants": len(tier_1),
        "tier_2_candidate_variants": len(tier_2),
        "tier_3_review_variants": len(tier_3),
        "tier_4_low_priority_variants": len(tier_4)
    },
    "outputs": {
        "ranked_variants": str(OUTDIR / "ranked_variants.tsv"),
        "high_confidence_variants": str(OUTDIR / "high_confidence_variants.tsv"),
        "tier_1_high_priority_variants": str(OUTDIR / "tier_1_high_priority_variants.tsv"),
        "tier_2_candidate_variants": str(OUTDIR / "tier_2_candidate_variants.tsv"),
        "tier_3_review_variants": str(OUTDIR / "tier_3_review_variants.tsv"),
        "tier_4_low_priority_variants": str(OUTDIR / "tier_4_low_priority_variants.tsv"),
        "review_tier_summary": str(OUTDIR / "review_tier_summary.tsv"),
        "review_reason_summary": str(OUTDIR / "review_reason_summary.tsv"),
        "high_confidence_gene_summary": str(OUTDIR / "high_confidence_gene_summary.tsv"),
        "prioritization_summary": str(OUTDIR / "prioritization_summary.tsv")
    }
}

with (OUTDIR / "prioritization_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("High-impact variant prioritization complete.")
print(f"Ranked variants: {len(ranked_rows)}")
print(f"High-confidence variants: {len(high_confidence)}")
print(f"Tier 1 high-priority variants: {len(tier_1)}")
print(f"Tier 2 candidate variants: {len(tier_2)}")
print(f"Outputs written to: {OUTDIR}")