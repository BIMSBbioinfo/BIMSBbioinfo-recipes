#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("variant_qc_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

ANNOTATED_VARIANTS = Path("build_annotated_variant_table/annotated_variants.tsv")
TABLE_MANIFEST = Path("build_annotated_variant_table/annotated_variant_table_manifest.json")


TRANSITIONS = {
    ("A", "G"),
    ("G", "A"),
    ("C", "T"),
    ("T", "C"),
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


def yes_no(value):
    return "yes" if norm(value).lower() == "yes" else "no"


def count_by(rows, field, empty_label="unknown"):
    counts = {}

    for row in rows:
        value = norm(row.get(field)) or empty_label
        counts[value] = counts.get(value, 0) + 1

    return [
        {field: key, "variant_count": value}
        for key, value in sorted(counts.items())
    ]


def count_by_multi(rows, field, output_field):
    counts = {}

    for row in rows:
        value = norm(row.get(field))
        if not value:
            counts["none"] = counts.get("none", 0) + 1
            continue

        parts = [part.strip() for part in value.split(",") if part.strip()]
        if not parts:
            counts["none"] = counts.get("none", 0) + 1
            continue

        for part in parts:
            counts[part] = counts.get(part, 0) + 1

    return [
        {output_field: key, "variant_count": value}
        for key, value in sorted(counts.items())
    ]


def numeric_summary(rows, field):
    values = [
        to_float(row.get(field))
        for row in rows
        if to_float(row.get(field)) is not None
    ]

    if not values:
        return {
            "metric": field,
            "count": 0,
            "min": "",
            "median": "",
            "mean": "",
            "max": ""
        }

    values_sorted = sorted(values)
    n = len(values_sorted)

    if n % 2 == 1:
        median = values_sorted[n // 2]
    else:
        median = (values_sorted[n // 2 - 1] + values_sorted[n // 2]) / 2

    return {
        "metric": field,
        "count": n,
        "min": min(values_sorted),
        "median": median,
        "mean": sum(values_sorted) / n,
        "max": max(values_sorted)
    }


def titv_summary(rows):
    transitions = 0
    transversions = 0
    skipped = 0

    for row in rows:
        ref = norm(row.get("ref")).upper()
        alt = norm(row.get("alt")).upper()

        if len(ref) != 1 or len(alt) != 1:
            skipped += 1
            continue

        if (ref, alt) in TRANSITIONS:
            transitions += 1
        else:
            transversions += 1

    ratio = ""
    if transversions > 0:
        ratio = transitions / transversions

    return [
        {"metric": "transitions", "value": transitions},
        {"metric": "transversions", "value": transversions},
        {"metric": "titv_ratio", "value": ratio},
        {"metric": "non_snv_skipped", "value": skipped}
    ]


def depth_bins(rows):
    bins = {
        "missing": 0,
        "0_9": 0,
        "10_29": 0,
        "30_99": 0,
        "100_plus": 0,
    }

    for row in rows:
        depth = to_float(row.get("depth"))

        if depth is None:
            bins["missing"] += 1
        elif depth < 10:
            bins["0_9"] += 1
        elif depth < 30:
            bins["10_29"] += 1
        elif depth < 100:
            bins["30_99"] += 1
        else:
            bins["100_plus"] += 1

    return [
        {"depth_bin": key, "variant_count": value}
        for key, value in bins.items()
    ]


def quality_bins(rows):
    bins = {
        "missing": 0,
        "0_29": 0,
        "30_59": 0,
        "60_99": 0,
        "100_plus": 0,
    }

    for row in rows:
        qual = to_float(row.get("qual"))

        if qual is None:
            bins["missing"] += 1
        elif qual < 30:
            bins["0_29"] += 1
        elif qual < 60:
            bins["30_59"] += 1
        elif qual < 100:
            bins["60_99"] += 1
        else:
            bins["100_plus"] += 1

    return [
        {"quality_bin": key, "variant_count": value}
        for key, value in bins.items()
    ]


def genotype_pattern_summary(rows):
    output = []

    for row in rows:
        sample_count = to_int(row.get("sample_count"))
        alt_samples = to_int(row.get("samples_with_alt_count"))
        hom_ref = to_int(row.get("hom_ref_count"))
        het = to_int(row.get("het_count"))
        hom_alt = to_int(row.get("hom_alt_count"))
        missing = to_int(row.get("missing_gt_count"))

        if sample_count <= 0:
            alt_fraction = ""
        else:
            alt_fraction = alt_samples / sample_count

        output.append({
            "variant_id": row.get("variant_id", ""),
            "chrom": row.get("chrom", ""),
            "pos": row.get("pos", ""),
            "ref": row.get("ref", ""),
            "alt": row.get("alt", ""),
            "sample_count": sample_count,
            "samples_with_alt_count": alt_samples,
            "alt_sample_fraction": alt_fraction,
            "hom_ref_count": hom_ref,
            "het_count": het,
            "hom_alt_count": hom_alt,
            "missing_gt_count": missing
        })

    output.sort(
        key=lambda row: (
            -float(row["alt_sample_fraction"]) if row["alt_sample_fraction"] != "" else 1,
            row["chrom"],
            to_int(row["pos"])
        )
    )

    return output


table_manifest = read_json(TABLE_MANIFEST)

if table_manifest.get("status") == "ERROR":
    raise SystemExit("Build Annotated Variant Table reported ERROR. Fix that node before QC summary.")

if not ANNOTATED_VARIANTS.exists():
    raise SystemExit(f"Annotated variant table does not exist: {ANNOTATED_VARIANTS}")

variants = read_tsv(ANNOTATED_VARIANTS)

if not variants:
    raise SystemExit("Annotated variant table contains no rows.")

write_tsv(
    OUTDIR / "chromosome_counts.tsv",
    count_by(variants, "chrom"),
    ["chrom", "variant_count"]
)

write_tsv(
    OUTDIR / "variant_class_counts.tsv",
    count_by(variants, "variant_class"),
    ["variant_class", "variant_count"]
)

write_tsv(
    OUTDIR / "filter_counts.tsv",
    count_by(variants, "filter"),
    ["filter", "variant_count"]
)

write_tsv(
    OUTDIR / "impact_counts.tsv",
    count_by(variants, "primary_impact"),
    ["primary_impact", "variant_count"]
)

write_tsv(
    OUTDIR / "consequence_counts.tsv",
    count_by(variants, "primary_consequence"),
    ["primary_consequence", "variant_count"]
)

write_tsv(
    OUTDIR / "known_variant_counts.tsv",
    count_by(variants, "known_variant_match"),
    ["known_variant_match", "variant_count"]
)

write_tsv(
    OUTDIR / "clinical_significance_counts.tsv",
    count_by(variants, "clinvar_significance", empty_label="not_in_known_database"),
    ["clinvar_significance", "variant_count"]
)

write_tsv(
    OUTDIR / "rare_frequency_counts.tsv",
    count_by(variants, "rare_by_population_af"),
    ["rare_by_population_af", "variant_count"]
)

write_tsv(
    OUTDIR / "priority_gene_counts.tsv",
    count_by(variants, "priority_gene_match"),
    ["priority_gene_match", "variant_count"]
)

write_tsv(
    OUTDIR / "gene_counts.tsv",
    count_by_multi(variants, "all_gene_names", "gene_name"),
    ["gene_name", "variant_count"]
)

write_tsv(
    OUTDIR / "annotation_flag_counts.tsv",
    count_by_multi(variants, "annotation_flags", "annotation_flag"),
    ["annotation_flag", "variant_count"]
)

write_tsv(
    OUTDIR / "titv_summary.tsv",
    titv_summary(variants),
    ["metric", "value"]
)

write_tsv(
    OUTDIR / "depth_bins.tsv",
    depth_bins(variants),
    ["depth_bin", "variant_count"]
)

write_tsv(
    OUTDIR / "quality_bins.tsv",
    quality_bins(variants),
    ["quality_bin", "variant_count"]
)

write_tsv(
    OUTDIR / "numeric_qc_summary.tsv",
    [
        numeric_summary(variants, "qual"),
        numeric_summary(variants, "depth"),
        numeric_summary(variants, "mapping_quality"),
        numeric_summary(variants, "population_af"),
        numeric_summary(variants, "priority_score")
    ],
    ["metric", "count", "min", "median", "mean", "max"]
)

write_tsv(
    OUTDIR / "genotype_pattern_summary.tsv",
    genotype_pattern_summary(variants),
    [
        "variant_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "sample_count",
        "samples_with_alt_count",
        "alt_sample_fraction",
        "hom_ref_count",
        "het_count",
        "hom_alt_count",
        "missing_gt_count"
    ]
)

pass_variants = sum(1 for row in variants if norm(row.get("filter")) == "PASS")
non_pass_variants = len(variants) - pass_variants
known_matches = sum(1 for row in variants if yes_no(row.get("known_variant_match")) == "yes")
clinical_variants = sum(1 for row in variants if yes_no(row.get("clinically_relevant")) == "yes")
priority_gene_variants = sum(1 for row in variants if yes_no(row.get("priority_gene_match")) == "yes")
high_impact = sum(1 for row in variants if norm(row.get("primary_impact")).upper() == "HIGH")
moderate_impact = sum(1 for row in variants if norm(row.get("primary_impact")).upper() == "MODERATE")
rare_variants = sum(1 for row in variants if norm(row.get("rare_by_population_af")) == "yes")

summary_rows = [
    {"metric": "total_variants", "value": len(variants)},
    {"metric": "pass_filter_variants", "value": pass_variants},
    {"metric": "non_pass_filter_variants", "value": non_pass_variants},
    {"metric": "known_variant_matches", "value": known_matches},
    {"metric": "clinically_relevant_variants", "value": clinical_variants},
    {"metric": "priority_gene_variants", "value": priority_gene_variants},
    {"metric": "high_impact_variants", "value": high_impact},
    {"metric": "moderate_impact_variants", "value": moderate_impact},
    {"metric": "rare_variants", "value": rare_variants},
    {"metric": "chromosome_count", "value": len({norm(row.get("chrom")) for row in variants if norm(row.get("chrom"))})},
    {"metric": "gene_count", "value": len({
        gene.strip()
        for row in variants
        for gene in norm(row.get("all_gene_names")).split(",")
        if gene.strip()
    })}
]

write_tsv(
    OUTDIR / "variant_qc_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS",
    "inputs": {
        "annotated_variants": str(ANNOTATED_VARIANTS),
        "annotated_variant_table_manifest": str(TABLE_MANIFEST) if TABLE_MANIFEST.exists() else None
    },
    "counts": {
        "total_variants": len(variants),
        "pass_filter_variants": pass_variants,
        "non_pass_filter_variants": non_pass_variants,
        "known_variant_matches": known_matches,
        "clinically_relevant_variants": clinical_variants,
        "priority_gene_variants": priority_gene_variants,
        "high_impact_variants": high_impact,
        "moderate_impact_variants": moderate_impact,
        "rare_variants": rare_variants
    },
    "outputs": {
        "variant_qc_summary": str(OUTDIR / "variant_qc_summary.tsv"),
        "chromosome_counts": str(OUTDIR / "chromosome_counts.tsv"),
        "variant_class_counts": str(OUTDIR / "variant_class_counts.tsv"),
        "filter_counts": str(OUTDIR / "filter_counts.tsv"),
        "impact_counts": str(OUTDIR / "impact_counts.tsv"),
        "consequence_counts": str(OUTDIR / "consequence_counts.tsv"),
        "known_variant_counts": str(OUTDIR / "known_variant_counts.tsv"),
        "clinical_significance_counts": str(OUTDIR / "clinical_significance_counts.tsv"),
        "rare_frequency_counts": str(OUTDIR / "rare_frequency_counts.tsv"),
        "priority_gene_counts": str(OUTDIR / "priority_gene_counts.tsv"),
        "gene_counts": str(OUTDIR / "gene_counts.tsv"),
        "annotation_flag_counts": str(OUTDIR / "annotation_flag_counts.tsv"),
        "titv_summary": str(OUTDIR / "titv_summary.tsv"),
        "depth_bins": str(OUTDIR / "depth_bins.tsv"),
        "quality_bins": str(OUTDIR / "quality_bins.tsv"),
        "numeric_qc_summary": str(OUTDIR / "numeric_qc_summary.tsv"),
        "genotype_pattern_summary": str(OUTDIR / "genotype_pattern_summary.tsv")
    }
}

with (OUTDIR / "variant_qc_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Variant QC summary complete.")
print(f"Total variants: {len(variants)}")
print(f"PASS variants: {pass_variants}")
print(f"Known variant matches: {known_matches}")
print(f"Clinically relevant variants: {clinical_variants}")
print(f"Priority-gene variants: {priority_gene_variants}")
print(f"Outputs written to: {OUTDIR}")