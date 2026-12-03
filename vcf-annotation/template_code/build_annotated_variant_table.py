#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("build_annotated_variant_table")
OUTDIR.mkdir(parents=True, exist_ok=True)

KNOWN_ANNOTATED_VARIANTS = Path("add_known_variant_annotations/known_annotated_variants.tsv")
KNOWN_MANIFEST = Path("add_known_variant_annotations/known_annotation_manifest.json")


IMPACT_RANK = {
    "HIGH": 1,
    "MODERATE": 2,
    "LOW": 3,
    "MODIFIER": 4,
    "": 9,
}

CONSEQUENCE_RANK = {
    "frameshift_variant": 1,
    "splice_region_variant": 2,
    "inframe_insertion": 3,
    "inframe_deletion": 3,
    "coding_sequence_variant": 4,
    "cds_variant": 4,
    "exon_variant": 5,
    "non_coding_exon_variant": 5,
    "intron_variant": 6,
    "regulatory_region_variant": 7,
    "upstream_gene_variant": 8,
    "downstream_gene_variant": 8,
    "intergenic_variant": 9,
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


def impact_rank(value):
    return IMPACT_RANK.get(norm(value).upper(), 9)


def consequence_rank(value):
    return CONSEQUENCE_RANK.get(norm(value), 99)


def yes_no(value):
    return "yes" if norm(value).lower() == "yes" else "no"


def clinical_score(row):
    label = norm(row.get("clinvar_significance")).lower()

    if label == "pathogenic":
        return 5
    if label == "likely_pathogenic":
        return 4
    if label in {"uncertain_significance", "vus", "conflicting_interpretations"}:
        return 3
    if label == "likely_benign":
        return 1
    if label == "benign":
        return 0
    return 2 if yes_no(row.get("known_variant_match")) == "yes" else 0


def compute_priority_score(row):
    score = 0

    impact = norm(row.get("primary_impact")).upper()
    if impact == "HIGH":
        score += 5
    elif impact == "MODERATE":
        score += 3
    elif impact == "LOW":
        score += 1

    consequence = norm(row.get("primary_consequence"))
    if consequence in {"frameshift_variant", "splice_region_variant"}:
        score += 3
    elif consequence in {"inframe_insertion", "inframe_deletion", "coding_sequence_variant", "cds_variant"}:
        score += 2
    elif consequence == "regulatory_region_variant":
        score += 1

    score += clinical_score(row)

    if yes_no(row.get("priority_gene_match")) == "yes":
        score += 3

    if yes_no(row.get("rare_by_population_af")) == "yes":
        score += 2

    if yes_no(row.get("clinically_relevant")) == "yes":
        score += 2

    if yes_no(row.get("known_variant_match")) == "yes":
        score += 1

    if norm(row.get("filter")) not in {"", ".", "PASS"}:
        score -= 2

    if norm(row.get("ref_fasta_match")) == "no":
        score -= 4

    return score


def variant_label(row):
    gene = norm(row.get("gene_name")) or norm(row.get("all_gene_names"))
    consequence = norm(row.get("primary_consequence")) or norm(row.get("consequence"))
    return f"{gene}:{consequence}" if gene else consequence


known_manifest = read_json(KNOWN_MANIFEST)

if known_manifest.get("status") == "ERROR":
    raise SystemExit("Add Known Variant Annotations reported ERROR. Fix that node before building the table.")

if not KNOWN_ANNOTATED_VARIANTS.exists():
    raise SystemExit(f"Known-annotated variant table does not exist: {KNOWN_ANNOTATED_VARIANTS}")

rows = read_tsv(KNOWN_ANNOTATED_VARIANTS)

if not rows:
    raise SystemExit("Known-annotated variant table contains no rows.")

output_rows = []

for row in rows:
    output = {}

    output["variant_id"] = norm(row.get("normalized_variant_id"))
    output["chrom"] = norm(row.get("chrom"))
    output["pos"] = norm(row.get("pos"))
    output["end"] = norm(row.get("end"))
    output["ref"] = norm(row.get("ref"))
    output["alt"] = norm(row.get("alt"))
    output["variant_class"] = norm(row.get("variant_class"))
    output["filter"] = norm(row.get("filter"))
    output["qual"] = norm(row.get("qual"))
    output["depth"] = norm(row.get("info_dp"))
    output["mapping_quality"] = norm(row.get("info_mq"))
    output["ref_fasta_match"] = norm(row.get("ref_fasta_match"))

    output["primary_consequence"] = norm(row.get("primary_consequence") or row.get("consequence"))
    output["primary_impact"] = norm(row.get("primary_impact") or row.get("impact"))
    output["all_consequences"] = norm(row.get("all_consequences"))
    output["gene_id"] = norm(row.get("gene_id"))
    output["gene_name"] = norm(row.get("gene_name"))
    output["all_gene_ids"] = norm(row.get("all_gene_ids"))
    output["all_gene_names"] = norm(row.get("all_gene_names"))
    output["gene_biotype"] = norm(row.get("gene_biotype"))
    output["transcript_id"] = norm(row.get("transcript_id"))
    output["all_transcript_ids"] = norm(row.get("all_transcript_ids"))
    output["feature"] = norm(row.get("feature"))
    output["strand"] = norm(row.get("strand"))
    output["distance_to_gene"] = norm(row.get("distance_to_gene"))
    output["regulatory_region_name"] = norm(row.get("regulatory_region_name"))
    output["regulatory_region_type"] = norm(row.get("regulatory_region_type"))
    output["all_regulatory_regions"] = norm(row.get("all_regulatory_regions"))

    output["known_variant_match"] = yes_no(row.get("known_variant_match"))
    output["dbsnp_id"] = norm(row.get("dbsnp_id"))
    output["clinvar_significance"] = norm(row.get("clinvar_significance"))
    output["all_clinical_significance_labels"] = norm(row.get("all_clinical_significance_labels"))
    output["population_af"] = norm(row.get("population_af"))
    output["rare_by_population_af"] = norm(row.get("rare_by_population_af"))
    output["clinically_relevant"] = yes_no(row.get("clinically_relevant"))

    output["priority_gene_match"] = yes_no(row.get("priority_gene_match"))
    output["priority_gene_ids"] = norm(row.get("priority_gene_ids"))
    output["priority_gene_names"] = norm(row.get("priority_gene_names"))
    output["priority_gene_categories"] = norm(row.get("priority_gene_categories"))
    output["priority_gene_reasons"] = norm(row.get("priority_gene_reasons"))

    output["sample_count"] = norm(row.get("sample_count"))
    output["samples_with_alt_count"] = norm(row.get("samples_with_alt_count"))
    output["hom_ref_count"] = norm(row.get("hom_ref_count"))
    output["het_count"] = norm(row.get("het_count"))
    output["hom_alt_count"] = norm(row.get("hom_alt_count"))
    output["missing_gt_count"] = norm(row.get("missing_gt_count"))

    output["annotation_flags"] = norm(row.get("annotation_flags"))
    output["annotation_record_count"] = norm(row.get("annotation_record_count"))
    output["variant_label"] = variant_label(row)
    output["priority_score"] = compute_priority_score(row)

    output["original_variant_id"] = norm(row.get("original_variant_id"))
    output["original_pos"] = norm(row.get("original_pos"))
    output["original_ref"] = norm(row.get("original_ref"))
    output["original_alt"] = norm(row.get("original_alt"))
    output["original_alt_index"] = norm(row.get("original_alt_index"))
    output["source_line"] = norm(row.get("source_line"))

    output_rows.append(output)

output_rows.sort(
    key=lambda row: (
        -to_int(row.get("priority_score")),
        impact_rank(row.get("primary_impact")),
        consequence_rank(row.get("primary_consequence")),
        row.get("chrom", ""),
        to_int(row.get("pos")),
        row.get("alt", "")
    )
)

fieldnames = [
    "variant_id",
    "chrom",
    "pos",
    "end",
    "ref",
    "alt",
    "variant_class",
    "filter",
    "qual",
    "depth",
    "mapping_quality",
    "ref_fasta_match",
    "primary_consequence",
    "primary_impact",
    "all_consequences",
    "gene_id",
    "gene_name",
    "all_gene_ids",
    "all_gene_names",
    "gene_biotype",
    "transcript_id",
    "all_transcript_ids",
    "feature",
    "strand",
    "distance_to_gene",
    "regulatory_region_name",
    "regulatory_region_type",
    "all_regulatory_regions",
    "known_variant_match",
    "dbsnp_id",
    "clinvar_significance",
    "all_clinical_significance_labels",
    "population_af",
    "rare_by_population_af",
    "clinically_relevant",
    "priority_gene_match",
    "priority_gene_ids",
    "priority_gene_names",
    "priority_gene_categories",
    "priority_gene_reasons",
    "sample_count",
    "samples_with_alt_count",
    "hom_ref_count",
    "het_count",
    "hom_alt_count",
    "missing_gt_count",
    "annotation_flags",
    "annotation_record_count",
    "variant_label",
    "priority_score",
    "original_variant_id",
    "original_pos",
    "original_ref",
    "original_alt",
    "original_alt_index",
    "source_line"
]

main_table = OUTDIR / "annotated_variants.tsv"
write_tsv(main_table, output_rows, fieldnames)

high_or_moderate = [
    row for row in output_rows
    if norm(row.get("primary_impact")).upper() in {"HIGH", "MODERATE"}
]

clinical = [
    row for row in output_rows
    if yes_no(row.get("clinically_relevant")) == "yes"
]

rare = [
    row for row in output_rows
    if norm(row.get("rare_by_population_af")) == "yes"
]

priority_gene = [
    row for row in output_rows
    if yes_no(row.get("priority_gene_match")) == "yes"
]

coding_or_regulatory = [
    row for row in output_rows
    if norm(row.get("primary_consequence")) in {
        "frameshift_variant",
        "splice_region_variant",
        "inframe_insertion",
        "inframe_deletion",
        "coding_sequence_variant",
        "cds_variant",
        "exon_variant",
        "non_coding_exon_variant",
        "regulatory_region_variant"
    }
]

top_priority = [
    row for row in output_rows
    if to_int(row.get("priority_score")) >= 7
]

write_tsv(
    OUTDIR / "high_or_moderate_impact_variants.tsv",
    high_or_moderate,
    fieldnames
)

write_tsv(
    OUTDIR / "clinically_relevant_variants.tsv",
    clinical,
    fieldnames
)

write_tsv(
    OUTDIR / "rare_variants.tsv",
    rare,
    fieldnames
)

write_tsv(
    OUTDIR / "priority_gene_variants.tsv",
    priority_gene,
    fieldnames
)

write_tsv(
    OUTDIR / "coding_or_regulatory_variants.tsv",
    coding_or_regulatory,
    fieldnames
)

write_tsv(
    OUTDIR / "top_priority_variants.tsv",
    top_priority,
    fieldnames
)

impact_counts = {}
consequence_counts = {}
class_counts = {}
chrom_counts = {}
filter_counts = {}

for row in output_rows:
    impact = norm(row.get("primary_impact")) or "unknown"
    consequence = norm(row.get("primary_consequence")) or "unknown"
    variant_class = norm(row.get("variant_class")) or "unknown"
    chrom = norm(row.get("chrom")) or "unknown"
    filt = norm(row.get("filter")) or "unknown"

    impact_counts[impact] = impact_counts.get(impact, 0) + 1
    consequence_counts[consequence] = consequence_counts.get(consequence, 0) + 1
    class_counts[variant_class] = class_counts.get(variant_class, 0) + 1
    chrom_counts[chrom] = chrom_counts.get(chrom, 0) + 1
    filter_counts[filt] = filter_counts.get(filt, 0) + 1

write_tsv(
    OUTDIR / "impact_summary.tsv",
    [
        {"impact": key, "variant_count": value}
        for key, value in sorted(impact_counts.items(), key=lambda item: (impact_rank(item[0]), item[0]))
    ],
    ["impact", "variant_count"]
)

write_tsv(
    OUTDIR / "consequence_summary.tsv",
    [
        {"consequence": key, "variant_count": value}
        for key, value in sorted(consequence_counts.items(), key=lambda item: (consequence_rank(item[0]), item[0]))
    ],
    ["consequence", "variant_count"]
)

write_tsv(
    OUTDIR / "variant_class_summary.tsv",
    [
        {"variant_class": key, "variant_count": value}
        for key, value in sorted(class_counts.items())
    ],
    ["variant_class", "variant_count"]
)

write_tsv(
    OUTDIR / "chromosome_summary.tsv",
    [
        {"chrom": key, "variant_count": value}
        for key, value in sorted(chrom_counts.items())
    ],
    ["chrom", "variant_count"]
)

write_tsv(
    OUTDIR / "filter_summary.tsv",
    [
        {"filter": key, "variant_count": value}
        for key, value in sorted(filter_counts.items())
    ],
    ["filter", "variant_count"]
)

summary_rows = [
    {"metric": "annotated_variants", "value": len(output_rows)},
    {"metric": "high_or_moderate_impact_variants", "value": len(high_or_moderate)},
    {"metric": "clinically_relevant_variants", "value": len(clinical)},
    {"metric": "rare_variants", "value": len(rare)},
    {"metric": "priority_gene_variants", "value": len(priority_gene)},
    {"metric": "coding_or_regulatory_variants", "value": len(coding_or_regulatory)},
    {"metric": "top_priority_variants_score_ge_7", "value": len(top_priority)},
    {"metric": "known_variant_matches", "value": sum(1 for row in output_rows if row.get("known_variant_match") == "yes")},
    {"metric": "pass_filter_variants", "value": sum(1 for row in output_rows if row.get("filter") == "PASS")}
]

write_tsv(
    OUTDIR / "annotated_variant_table_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS",
    "inputs": {
        "known_annotated_variants": str(KNOWN_ANNOTATED_VARIANTS),
        "known_annotation_manifest": str(KNOWN_MANIFEST) if KNOWN_MANIFEST.exists() else None
    },
    "counts": {
        "annotated_variants": len(output_rows),
        "high_or_moderate_impact_variants": len(high_or_moderate),
        "clinically_relevant_variants": len(clinical),
        "rare_variants": len(rare),
        "priority_gene_variants": len(priority_gene),
        "coding_or_regulatory_variants": len(coding_or_regulatory),
        "top_priority_variants": len(top_priority)
    },
    "outputs": {
        "annotated_variants": str(main_table),
        "high_or_moderate_impact_variants": str(OUTDIR / "high_or_moderate_impact_variants.tsv"),
        "clinically_relevant_variants": str(OUTDIR / "clinically_relevant_variants.tsv"),
        "rare_variants": str(OUTDIR / "rare_variants.tsv"),
        "priority_gene_variants": str(OUTDIR / "priority_gene_variants.tsv"),
        "coding_or_regulatory_variants": str(OUTDIR / "coding_or_regulatory_variants.tsv"),
        "top_priority_variants": str(OUTDIR / "top_priority_variants.tsv"),
        "impact_summary": str(OUTDIR / "impact_summary.tsv"),
        "consequence_summary": str(OUTDIR / "consequence_summary.tsv"),
        "variant_class_summary": str(OUTDIR / "variant_class_summary.tsv"),
        "chromosome_summary": str(OUTDIR / "chromosome_summary.tsv"),
        "filter_summary": str(OUTDIR / "filter_summary.tsv"),
        "annotated_variant_table_summary": str(OUTDIR / "annotated_variant_table_summary.tsv")
    }
}

with (OUTDIR / "annotated_variant_table_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Annotated variant table built.")
print(f"Annotated variants: {len(output_rows)}")
print(f"High/moderate impact variants: {len(high_or_moderate)}")
print(f"Clinically relevant variants: {len(clinical)}")
print(f"Priority-gene variants: {len(priority_gene)}")
print(f"Outputs written to: {OUTDIR}")