#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("annotate_variant_consequences")
OUTDIR.mkdir(parents=True, exist_ok=True)

NORMALIZED_VARIANTS = Path("normalize_and_split_variants/normalized_split_variants.tsv")
NORMALIZED_MANIFEST = Path("normalize_and_split_variants/normalized_variant_manifest.json")
RESOURCE_MANIFEST = Path("check_annotation_resources/annotation_resource_manifest.json")
ANNOTATION_FEATURES = Path("check_annotation_resources/annotation_features.tsv")
GENE_TABLE = Path("check_annotation_resources/gene_table.tsv")
REGULATORY_REGIONS = Path("check_annotation_resources/regulatory_regions.tsv")

UPSTREAM_DOWNSTREAM_WINDOW = 5000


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

IMPACT_BY_CONSEQUENCE = {
    "frameshift_variant": "HIGH",
    "splice_region_variant": "MODERATE",
    "inframe_insertion": "MODERATE",
    "inframe_deletion": "MODERATE",
    "coding_sequence_variant": "MODERATE",
    "cds_variant": "MODERATE",
    "exon_variant": "LOW",
    "non_coding_exon_variant": "LOW",
    "intron_variant": "MODIFIER",
    "regulatory_region_variant": "MODIFIER",
    "upstream_gene_variant": "MODIFIER",
    "downstream_gene_variant": "MODIFIER",
    "intergenic_variant": "MODIFIER",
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


def as_int(value, default=None):
    try:
        return int(value)
    except Exception:
        return default


def intervals_overlap(start_a, end_a, start_b, end_b):
    return start_a <= end_b and start_b <= end_a


def variant_span(variant):
    start = as_int(variant["pos"])
    ref = variant.get("ref", "")
    span = max(1, len(ref))
    end = start + span - 1
    return start, end


def classify_coding_consequence(variant):
    ref = variant.get("ref", "")
    alt = variant.get("alt", "")
    variant_class = variant.get("variant_class", "")

    length_change = len(alt) - len(ref)

    if variant_class == "insertion":
        if abs(length_change) % 3 == 0:
            return "inframe_insertion"
        return "frameshift_variant"

    if variant_class == "deletion":
        if abs(length_change) % 3 == 0:
            return "inframe_deletion"
        return "frameshift_variant"

    if variant_class in {"snp", "mnp"}:
        return "coding_sequence_variant"

    return "cds_variant"


def impact_for(consequence):
    return IMPACT_BY_CONSEQUENCE.get(consequence, "MODIFIER")


def rank_for(record):
    return CONSEQUENCE_RANK.get(record["consequence"], 99)


def feature_key(row):
    return (
        row.get("chrom", ""),
        as_int(row.get("start"), 0),
        as_int(row.get("end"), 0),
        row.get("feature", ""),
        row.get("gene_id", ""),
        row.get("transcript_id", "")
    )


def load_features():
    rows = read_tsv(ANNOTATION_FEATURES)
    features = []

    for row in rows:
        start = as_int(row.get("start"))
        end = as_int(row.get("end"))

        if start is None or end is None:
            continue

        row["start"] = start
        row["end"] = end
        features.append(row)

    return sorted(features, key=feature_key)


def load_genes():
    rows = read_tsv(GENE_TABLE)
    genes = []

    for row in rows:
        start = as_int(row.get("start"))
        end = as_int(row.get("end"))

        if start is None or end is None:
            continue

        row["start"] = start
        row["end"] = end
        genes.append(row)

    return sorted(genes, key=lambda row: (row.get("chrom", ""), row["start"], row["end"], row.get("gene_id", "")))


def load_regulatory_regions():
    rows = read_tsv(REGULATORY_REGIONS)
    regions = []

    for row in rows:
        start = as_int(row.get("start_1based"))
        end = as_int(row.get("end_1based"))

        if start is None or end is None:
            continue

        row["start_1based"] = start
        row["end_1based"] = end
        regions.append(row)

    return sorted(regions, key=lambda row: (row.get("chrom", ""), row["start_1based"], row["end_1based"]))


def gene_distance_and_orientation(var_start, var_end, gene):
    gene_start = gene["start"]
    gene_end = gene["end"]
    strand = gene.get("strand", "")

    if intervals_overlap(var_start, var_end, gene_start, gene_end):
        return 0, "overlapping_gene"

    if var_end < gene_start:
        distance = gene_start - var_end
        if strand == "-":
            relation = "downstream_gene_variant"
        else:
            relation = "upstream_gene_variant"
        return distance, relation

    distance = var_start - gene_end
    if strand == "-":
        relation = "upstream_gene_variant"
    else:
        relation = "downstream_gene_variant"
    return distance, relation


def find_splice_region(var_start, var_end, exon_features):
    for exon in exon_features:
        exon_start = exon["start"]
        exon_end = exon["end"]

        near_left = abs(var_end - exon_start) <= 2 or abs(var_start - exon_start) <= 2
        near_right = abs(var_start - exon_end) <= 2 or abs(var_end - exon_end) <= 2

        intronic_left = var_end < exon_start and exon_start - var_end <= 2
        intronic_right = var_start > exon_end and var_start - exon_end <= 2

        if near_left or near_right or intronic_left or intronic_right:
            return exon

    return None


def base_annotation_fields(variant):
    start, end = variant_span(variant)

    return {
        "normalized_variant_id": variant.get("normalized_variant_id", ""),
        "chrom": variant.get("chrom", ""),
        "start": start,
        "end": end,
        "pos": variant.get("pos", ""),
        "ref": variant.get("ref", ""),
        "alt": variant.get("alt", ""),
        "variant_class": variant.get("variant_class", ""),
        "qual": variant.get("qual", ""),
        "filter": variant.get("filter", ""),
        "info_dp": variant.get("info_dp", ""),
        "info_mq": variant.get("info_mq", ""),
        "ref_fasta_match": variant.get("ref_fasta_match", ""),
        "sample_count": variant.get("sample_count", ""),
        "samples_with_alt_count": variant.get("samples_with_alt_count", ""),
        "original_variant_id": variant.get("original_variant_id", ""),
        "original_pos": variant.get("original_pos", ""),
        "original_ref": variant.get("original_ref", ""),
        "original_alt": variant.get("original_alt", ""),
        "original_alt_index": variant.get("original_alt_index", ""),
        "source_line": variant.get("source_line", "")
    }


def make_consequence_record(variant, consequence, feature=None, gene=None, distance="", note=""):
    record = base_annotation_fields(variant)

    if feature is None:
        feature = {}

    if gene is None:
        gene = {}

    gene_id = feature.get("gene_id") or gene.get("gene_id", "")
    gene_name = feature.get("gene_name") or gene.get("gene_name", "")
    gene_biotype = feature.get("gene_biotype") or gene.get("gene_biotype", "")

    record.update({
        "consequence": consequence,
        "impact": impact_for(consequence),
        "gene_id": gene_id,
        "gene_name": gene_name,
        "gene_biotype": gene_biotype,
        "transcript_id": feature.get("transcript_id", ""),
        "feature": feature.get("feature", ""),
        "feature_start": feature.get("start", ""),
        "feature_end": feature.get("end", ""),
        "strand": feature.get("strand") or gene.get("strand", ""),
        "exon_number": feature.get("exon_number", ""),
        "distance_to_gene": distance,
        "regulatory_region_name": "",
        "regulatory_region_type": "",
        "annotation_note": note
    })

    return record


def make_regulatory_record(variant, region):
    record = base_annotation_fields(variant)

    record.update({
        "consequence": "regulatory_region_variant",
        "impact": impact_for("regulatory_region_variant"),
        "gene_id": "",
        "gene_name": "",
        "gene_biotype": "",
        "transcript_id": "",
        "feature": "regulatory_region",
        "feature_start": region.get("start_1based", ""),
        "feature_end": region.get("end_1based", ""),
        "strand": "",
        "exon_number": "",
        "distance_to_gene": "",
        "regulatory_region_name": region.get("region_name", ""),
        "regulatory_region_type": region.get("region_type", ""),
        "annotation_note": "overlaps_regulatory_region"
    })

    return record


normalized_manifest = read_json(NORMALIZED_MANIFEST)
resource_manifest = read_json(RESOURCE_MANIFEST)

if normalized_manifest.get("status") == "ERROR":
    raise SystemExit("Normalize and Split Variants reported ERROR. Fix that node before consequence annotation.")

if resource_manifest.get("status") == "ERROR":
    raise SystemExit("Check Annotation Resources reported ERROR. Fix that node before consequence annotation.")

if not NORMALIZED_VARIANTS.exists():
    raise SystemExit(f"Normalized variant table does not exist: {NORMALIZED_VARIANTS}")

if not ANNOTATION_FEATURES.exists():
    raise SystemExit(f"Annotation feature table does not exist: {ANNOTATION_FEATURES}")

if not GENE_TABLE.exists():
    raise SystemExit(f"Gene table does not exist: {GENE_TABLE}")

variants = read_tsv(NORMALIZED_VARIANTS)
features = load_features()
genes = load_genes()
regulatory_regions = load_regulatory_regions()

features_by_chrom = {}
genes_by_chrom = {}
regions_by_chrom = {}

for feature in features:
    features_by_chrom.setdefault(feature.get("chrom", ""), []).append(feature)

for gene in genes:
    genes_by_chrom.setdefault(gene.get("chrom", ""), []).append(gene)

for region in regulatory_regions:
    regions_by_chrom.setdefault(region.get("chrom", ""), []).append(region)

all_records = []

for variant in variants:
    chrom = variant.get("chrom", "")
    var_start, var_end = variant_span(variant)

    chrom_features = features_by_chrom.get(chrom, [])
    chrom_genes = genes_by_chrom.get(chrom, [])
    chrom_regions = regions_by_chrom.get(chrom, [])

    overlapping_genes = [
        gene for gene in chrom_genes
        if intervals_overlap(var_start, var_end, gene["start"], gene["end"])
    ]

    variant_records = []

    for gene in overlapping_genes:
        gene_id = gene.get("gene_id", "")

        gene_features = [
            feature for feature in chrom_features
            if feature.get("gene_id", "") == gene_id
        ]

        cds_overlaps = [
            feature for feature in gene_features
            if feature.get("feature", "") == "CDS"
            and intervals_overlap(var_start, var_end, feature["start"], feature["end"])
        ]

        exon_overlaps = [
            feature for feature in gene_features
            if feature.get("feature", "") == "exon"
            and intervals_overlap(var_start, var_end, feature["start"], feature["end"])
        ]

        utr_overlaps = [
            feature for feature in gene_features
            if feature.get("feature", "") in {"UTR", "five_prime_UTR", "three_prime_UTR"}
            and intervals_overlap(var_start, var_end, feature["start"], feature["end"])
        ]

        if cds_overlaps:
            consequence = classify_coding_consequence(variant)
            for feature in cds_overlaps:
                variant_records.append(
                    make_consequence_record(
                        variant,
                        consequence,
                        feature=feature,
                        gene=gene,
                        distance=0,
                        note="variant_overlaps_CDS"
                    )
                )

        elif exon_overlaps:
            for feature in exon_overlaps:
                consequence = "exon_variant"
                if feature.get("gene_biotype") and feature.get("gene_biotype") != "protein_coding":
                    consequence = "non_coding_exon_variant"

                variant_records.append(
                    make_consequence_record(
                        variant,
                        consequence,
                        feature=feature,
                        gene=gene,
                        distance=0,
                        note="variant_overlaps_exon"
                    )
                )

        elif utr_overlaps:
            for feature in utr_overlaps:
                variant_records.append(
                    make_consequence_record(
                        variant,
                        "exon_variant",
                        feature=feature,
                        gene=gene,
                        distance=0,
                        note="variant_overlaps_UTR"
                    )
                )

        else:
            exon_features = [
                feature for feature in gene_features
                if feature.get("feature", "") == "exon"
            ]

            splice_feature = find_splice_region(var_start, var_end, exon_features)

            if splice_feature is not None:
                variant_records.append(
                    make_consequence_record(
                        variant,
                        "splice_region_variant",
                        feature=splice_feature,
                        gene=gene,
                        distance=0,
                        note="variant_within_2bp_of_exon_boundary"
                    )
                )
            else:
                variant_records.append(
                    make_consequence_record(
                        variant,
                        "intron_variant",
                        feature={},
                        gene=gene,
                        distance=0,
                        note="variant_inside_gene_but_not_exon_or_CDS"
                    )
                )

    if not overlapping_genes:
        nearby_records = []

        for gene in chrom_genes:
            distance, relation = gene_distance_and_orientation(var_start, var_end, gene)
            if distance <= UPSTREAM_DOWNSTREAM_WINDOW:
                nearby_records.append((distance, relation, gene))

        nearby_records.sort(key=lambda item: (item[0], item[2].get("gene_id", "")))

        if nearby_records:
            min_distance = nearby_records[0][0]
            for distance, relation, gene in nearby_records:
                if distance != min_distance:
                    continue

                variant_records.append(
                    make_consequence_record(
                        variant,
                        relation,
                        feature={},
                        gene=gene,
                        distance=distance,
                        note=f"nearest_gene_within_{UPSTREAM_DOWNSTREAM_WINDOW}bp"
                    )
                )

    for region in chrom_regions:
        region_start = region["start_1based"]
        region_end = region["end_1based"]

        if intervals_overlap(var_start, var_end, region_start, region_end):
            variant_records.append(make_regulatory_record(variant, region))

    if not variant_records:
        variant_records.append(
            make_consequence_record(
                variant,
                "intergenic_variant",
                feature={},
                gene={},
                distance="",
                note="no_gene_or_regulatory_overlap"
            )
        )

    all_records.extend(variant_records)

annotation_fieldnames = [
    "normalized_variant_id",
    "chrom",
    "start",
    "end",
    "pos",
    "ref",
    "alt",
    "variant_class",
    "qual",
    "filter",
    "info_dp",
    "info_mq",
    "ref_fasta_match",
    "sample_count",
    "samples_with_alt_count",
    "original_variant_id",
    "original_pos",
    "original_ref",
    "original_alt",
    "original_alt_index",
    "source_line",
    "consequence",
    "impact",
    "gene_id",
    "gene_name",
    "gene_biotype",
    "transcript_id",
    "feature",
    "feature_start",
    "feature_end",
    "strand",
    "exon_number",
    "distance_to_gene",
    "regulatory_region_name",
    "regulatory_region_type",
    "annotation_note"
]

write_tsv(
    OUTDIR / "variant_consequences.tsv",
    all_records,
    annotation_fieldnames
)

records_by_variant = {}

for record in all_records:
    records_by_variant.setdefault(record["normalized_variant_id"], []).append(record)

primary_records = []

for variant_id, records in sorted(records_by_variant.items()):
    records_sorted = sorted(records, key=lambda row: (rank_for(row), row.get("gene_name", ""), row.get("transcript_id", "")))
    primary = dict(records_sorted[0])

    all_consequences = sorted({row["consequence"] for row in records}, key=lambda x: CONSEQUENCE_RANK.get(x, 99))
    all_genes = sorted({row["gene_name"] for row in records if row.get("gene_name")})
    all_gene_ids = sorted({row["gene_id"] for row in records if row.get("gene_id")})
    all_transcripts = sorted({row["transcript_id"] for row in records if row.get("transcript_id")})
    all_regulatory = sorted({
        row["regulatory_region_name"]
        for row in records
        if row.get("regulatory_region_name")
    })

    primary["primary_consequence"] = primary["consequence"]
    primary["primary_impact"] = primary["impact"]
    primary["all_consequences"] = ",".join(all_consequences)
    primary["all_gene_ids"] = ",".join(all_gene_ids)
    primary["all_gene_names"] = ",".join(all_genes)
    primary["all_transcript_ids"] = ",".join(all_transcripts)
    primary["all_regulatory_regions"] = ",".join(all_regulatory)
    primary["annotation_record_count"] = len(records)

    primary_records.append(primary)

primary_fieldnames = annotation_fieldnames + [
    "primary_consequence",
    "primary_impact",
    "all_consequences",
    "all_gene_ids",
    "all_gene_names",
    "all_transcript_ids",
    "all_regulatory_regions",
    "annotation_record_count"
]

write_tsv(
    OUTDIR / "primary_variant_consequences.tsv",
    primary_records,
    primary_fieldnames
)

consequence_counts = {}

for record in primary_records:
    consequence = record["primary_consequence"]
    consequence_counts[consequence] = consequence_counts.get(consequence, 0) + 1

consequence_summary = [
    {
        "consequence": consequence,
        "impact": impact_for(consequence),
        "variant_count": count
    }
    for consequence, count in sorted(
        consequence_counts.items(),
        key=lambda item: (CONSEQUENCE_RANK.get(item[0], 99), item[0])
    )
]

write_tsv(
    OUTDIR / "consequence_summary.tsv",
    consequence_summary,
    ["consequence", "impact", "variant_count"]
)

feature_counts = {}

for record in all_records:
    feature = record.get("feature") or record.get("consequence")
    feature_counts[feature] = feature_counts.get(feature, 0) + 1

feature_summary = [
    {
        "feature_or_context": feature,
        "annotation_record_count": count
    }
    for feature, count in sorted(feature_counts.items())
]

write_tsv(
    OUTDIR / "feature_overlap_summary.tsv",
    feature_summary,
    ["feature_or_context", "annotation_record_count"]
)

gene_variant_sets = {}

for record in all_records:
    gene_id = record.get("gene_id", "")
    gene_name = record.get("gene_name", "")

    if not gene_id and not gene_name:
        continue

    key = (gene_id, gene_name)
    gene_variant_sets.setdefault(key, set()).add(record["normalized_variant_id"])

gene_summary = [
    {
        "gene_id": gene_id,
        "gene_name": gene_name,
        "variant_count": len(variant_ids)
    }
    for (gene_id, gene_name), variant_ids in gene_variant_sets.items()
]

gene_summary.sort(key=lambda row: (-row["variant_count"], row["gene_name"], row["gene_id"]))

write_tsv(
    OUTDIR / "gene_variant_summary.tsv",
    gene_summary,
    ["gene_id", "gene_name", "variant_count"]
)

summary_rows = [
    {"metric": "input_normalized_variants", "value": len(variants)},
    {"metric": "annotation_records", "value": len(all_records)},
    {"metric": "primary_annotated_variants", "value": len(primary_records)},
    {"metric": "genes_with_variants", "value": len(gene_summary)},
    {"metric": "consequence_classes", "value": len(consequence_summary)},
    {"metric": "regulatory_regions_available", "value": len(regulatory_regions)}
]

write_tsv(
    OUTDIR / "annotation_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS",
    "inputs": {
        "normalized_variants": str(NORMALIZED_VARIANTS),
        "normalized_manifest": str(NORMALIZED_MANIFEST) if NORMALIZED_MANIFEST.exists() else None,
        "resource_manifest": str(RESOURCE_MANIFEST) if RESOURCE_MANIFEST.exists() else None,
        "annotation_features": str(ANNOTATION_FEATURES),
        "gene_table": str(GENE_TABLE),
        "regulatory_regions": str(REGULATORY_REGIONS) if REGULATORY_REGIONS.exists() else None
    },
    "counts": {
        "input_normalized_variants": len(variants),
        "annotation_records": len(all_records),
        "primary_annotated_variants": len(primary_records),
        "genes_with_variants": len(gene_summary),
        "consequence_classes": len(consequence_summary)
    },
    "outputs": {
        "variant_consequences": str(OUTDIR / "variant_consequences.tsv"),
        "primary_variant_consequences": str(OUTDIR / "primary_variant_consequences.tsv"),
        "consequence_summary": str(OUTDIR / "consequence_summary.tsv"),
        "feature_overlap_summary": str(OUTDIR / "feature_overlap_summary.tsv"),
        "gene_variant_summary": str(OUTDIR / "gene_variant_summary.tsv"),
        "annotation_summary": str(OUTDIR / "annotation_summary.tsv")
    }
}

with (OUTDIR / "consequence_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Variant consequence annotation complete.")
print(f"Input normalized variants: {len(variants)}")
print(f"Annotation records: {len(all_records)}")
print(f"Primary annotated variants: {len(primary_records)}")
print(f"Genes with variants: {len(gene_summary)}")
print(f"Outputs written to: {OUTDIR}")