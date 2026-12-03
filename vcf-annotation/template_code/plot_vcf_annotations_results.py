#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


OUTDIR = Path("plot_vcf_annotation_results")
PLOT_DIR = OUTDIR / "plots"
OUTDIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

ANNOTATED_VARIANTS = Path("build_annotated_variant_table/annotated_variants.tsv")
QC_MANIFEST = Path("variant_qc_summary/variant_qc_manifest.json")
PRIORITIZATION_MANIFEST = Path("prioritize_high_impact_variants/prioritization_manifest.json")

QC_TABLES = {
    "chromosome_counts": Path("variant_qc_summary/chromosome_counts.tsv"),
    "variant_class_counts": Path("variant_qc_summary/variant_class_counts.tsv"),
    "filter_counts": Path("variant_qc_summary/filter_counts.tsv"),
    "impact_counts": Path("variant_qc_summary/impact_counts.tsv"),
    "consequence_counts": Path("variant_qc_summary/consequence_counts.tsv"),
    "known_variant_counts": Path("variant_qc_summary/known_variant_counts.tsv"),
    "clinical_significance_counts": Path("variant_qc_summary/clinical_significance_counts.tsv"),
    "rare_frequency_counts": Path("variant_qc_summary/rare_frequency_counts.tsv"),
    "priority_gene_counts": Path("variant_qc_summary/priority_gene_counts.tsv"),
    "depth_bins": Path("variant_qc_summary/depth_bins.tsv"),
    "quality_bins": Path("variant_qc_summary/quality_bins.tsv"),
    "titv_summary": Path("variant_qc_summary/titv_summary.tsv"),
}

PRIORITY_TABLES = {
    "review_tier_summary": Path("prioritize_high_impact_variants/review_tier_summary.tsv"),
    "review_reason_summary": Path("prioritize_high_impact_variants/review_reason_summary.tsv"),
    "ranked_variants": Path("prioritize_high_impact_variants/ranked_variants.tsv"),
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


def save_barplot(rows, label_col, value_col, title, xlabel, ylabel, filename, max_labels=25):
    out_path = PLOT_DIR / filename

    if not rows:
        return {
            "plot": filename,
            "path": str(out_path),
            "status": "missing_input",
            "description": title
        }

    labels = [norm(row.get(label_col)) or "unknown" for row in rows]
    values = [to_float(row.get(value_col), 0) for row in rows]

    combined = list(zip(labels, values))
    combined = combined[:max_labels]

    labels = [item[0] for item in combined]
    values = [item[1] for item in combined]

    height = max(4, 0.35 * len(labels) + 1.5)

    plt.figure(figsize=(9, height))
    plt.barh(range(len(labels)), values, color="#4C78A8")
    plt.yticks(range(len(labels)), labels)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.gca().invert_yaxis()
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    plt.close()

    return {
        "plot": filename,
        "path": str(out_path),
        "status": "ok",
        "description": title
    }


def save_vertical_barplot(rows, label_col, value_col, title, xlabel, ylabel, filename):
    out_path = PLOT_DIR / filename

    if not rows:
        return {
            "plot": filename,
            "path": str(out_path),
            "status": "missing_input",
            "description": title
        }

    labels = [norm(row.get(label_col)) or "unknown" for row in rows]
    values = [to_float(row.get(value_col), 0) for row in rows]

    plt.figure(figsize=(9, 5))
    plt.bar(range(len(labels)), values, color="#59A14F")
    plt.xticks(range(len(labels)), labels, rotation=35, ha="right")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    plt.close()

    return {
        "plot": filename,
        "path": str(out_path),
        "status": "ok",
        "description": title
    }


def save_histogram(values, title, xlabel, ylabel, filename, bins=10, color="#F28E2B"):
    out_path = PLOT_DIR / filename
    values = [value for value in values if value is not None]

    if not values:
        return {
            "plot": filename,
            "path": str(out_path),
            "status": "missing_input",
            "description": title
        }

    plt.figure(figsize=(8, 5))
    plt.hist(values, bins=bins, color=color, edgecolor="white")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    plt.close()

    return {
        "plot": filename,
        "path": str(out_path),
        "status": "ok",
        "description": title
    }


def save_titv_plot(rows):
    out_path = PLOT_DIR / "titv_summary.png"

    values = {row.get("metric"): to_float(row.get("value"), 0) for row in rows}

    transitions = values.get("transitions", 0)
    transversions = values.get("transversions", 0)
    ratio = values.get("titv_ratio", None)

    if transitions == 0 and transversions == 0:
        return {
            "plot": "titv_summary.png",
            "path": str(out_path),
            "status": "missing_input",
            "description": "Transition/transversion summary"
        }

    plt.figure(figsize=(6, 5))
    plt.bar(["Transitions", "Transversions"], [transitions, transversions], color=["#4C78A8", "#E15759"])
    plt.ylabel("Variant count")
    title = "Transition/transversion summary"
    if ratio is not None:
        title += f" (Ti/Tv={ratio:.2f})"
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    plt.close()

    return {
        "plot": "titv_summary.png",
        "path": str(out_path),
        "status": "ok",
        "description": "Transition/transversion summary"
    }


def save_priority_scatter(rows):
    out_path = PLOT_DIR / "priority_score_by_position.png"

    if not rows:
        return {
            "plot": "priority_score_by_position.png",
            "path": str(out_path),
            "status": "missing_input",
            "description": "Priority score by variant order"
        }

    rows_sorted = sorted(
        rows,
        key=lambda row: (
            norm(row.get("chrom")),
            to_int(row.get("pos")),
            norm(row.get("alt"))
        )
    )

    x = list(range(1, len(rows_sorted) + 1))
    y = [to_float(row.get("review_score"), 0) for row in rows_sorted]
    labels = [norm(row.get("review_tier")) for row in rows_sorted]

    colors = []
    for label in labels:
        if label == "tier_1_high_priority":
            colors.append("#C62828")
        elif label == "tier_2_candidate":
            colors.append("#F28E2B")
        elif label == "tier_3_review":
            colors.append("#4C78A8")
        else:
            colors.append("#777777")

    plt.figure(figsize=(9, 5))
    plt.scatter(x, y, c=colors, s=60, alpha=0.9)
    plt.xlabel("Variant order by genomic position")
    plt.ylabel("Review score")
    plt.title("Priority score by genomic order")
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    plt.close()

    return {
        "plot": "priority_score_by_position.png",
        "path": str(out_path),
        "status": "ok",
        "description": "Priority score by variant order"
    }


qc_manifest = read_json(QC_MANIFEST)
prioritization_manifest = read_json(PRIORITIZATION_MANIFEST)

if qc_manifest.get("status") == "ERROR":
    raise SystemExit("Variant QC Summary reported ERROR. Fix that node before plotting.")

if prioritization_manifest.get("status") == "ERROR":
    raise SystemExit("Prioritize High-Impact Variants reported ERROR. Fix that node before plotting.")

if not ANNOTATED_VARIANTS.exists():
    raise SystemExit(f"Annotated variant table does not exist: {ANNOTATED_VARIANTS}")

annotated_variants = read_tsv(ANNOTATED_VARIANTS)
ranked_variants = read_tsv(PRIORITY_TABLES["ranked_variants"])

plot_manifest = []

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["chromosome_counts"]),
        "chrom",
        "variant_count",
        "Variants by chromosome",
        "Chromosome",
        "Variant count",
        "variants_by_chromosome.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["variant_class_counts"]),
        "variant_class",
        "variant_count",
        "Variants by class",
        "Variant class",
        "Variant count",
        "variants_by_class.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["impact_counts"]),
        "primary_impact",
        "variant_count",
        "Variants by predicted impact",
        "Impact",
        "Variant count",
        "variants_by_impact.png"
    )
)

plot_manifest.append(
    save_barplot(
        read_tsv(QC_TABLES["consequence_counts"]),
        "primary_consequence",
        "variant_count",
        "Variants by primary consequence",
        "Variant count",
        "Consequence",
        "variants_by_consequence.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["filter_counts"]),
        "filter",
        "variant_count",
        "Variants by FILTER status",
        "FILTER",
        "Variant count",
        "variants_by_filter.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["known_variant_counts"]),
        "known_variant_match",
        "variant_count",
        "Known variant match",
        "Known variant match",
        "Variant count",
        "known_variant_match.png"
    )
)

plot_manifest.append(
    save_barplot(
        read_tsv(QC_TABLES["clinical_significance_counts"]),
        "clinvar_significance",
        "variant_count",
        "Clinical significance labels",
        "Variant count",
        "Clinical significance",
        "clinical_significance.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["rare_frequency_counts"]),
        "rare_by_population_af",
        "variant_count",
        "Rarity by population allele frequency",
        "Rarity status",
        "Variant count",
        "rarity_by_population_af.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["priority_gene_counts"]),
        "priority_gene_match",
        "variant_count",
        "Priority-gene overlap",
        "Priority-gene match",
        "Variant count",
        "priority_gene_overlap.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["depth_bins"]),
        "depth_bin",
        "variant_count",
        "Variant depth bins",
        "Depth bin",
        "Variant count",
        "depth_bins.png"
    )
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(QC_TABLES["quality_bins"]),
        "quality_bin",
        "variant_count",
        "Variant quality bins",
        "Quality bin",
        "Variant count",
        "quality_bins.png"
    )
)

plot_manifest.append(
    save_titv_plot(read_tsv(QC_TABLES["titv_summary"]))
)

plot_manifest.append(
    save_vertical_barplot(
        read_tsv(PRIORITY_TABLES["review_tier_summary"]),
        "review_tier",
        "variant_count",
        "Review tiers",
        "Review tier",
        "Variant count",
        "review_tiers.png"
    )
)

plot_manifest.append(
    save_barplot(
        read_tsv(PRIORITY_TABLES["review_reason_summary"]),
        "review_reason",
        "variant_count",
        "Variant prioritization reasons",
        "Variant count",
        "Review reason",
        "review_reasons.png"
    )
)

plot_manifest.append(
    save_priority_scatter(ranked_variants)
)

plot_manifest.append(
    save_histogram(
        [to_float(row.get("priority_score")) for row in annotated_variants],
        "Initial priority score distribution",
        "Priority score",
        "Variant count",
        "initial_priority_score_distribution.png",
        bins=10,
        color="#76B7B2"
    )
)

plot_manifest.append(
    save_histogram(
        [to_float(row.get("review_score")) for row in ranked_variants],
        "Review score distribution",
        "Review score",
        "Variant count",
        "review_score_distribution.png",
        bins=10,
        color="#B07AA1"
    )
)

plot_manifest.append(
    save_histogram(
        [to_float(row.get("depth")) for row in annotated_variants],
        "Depth distribution",
        "Depth",
        "Variant count",
        "depth_distribution.png",
        bins=10,
        color="#59A14F"
    )
)

plot_manifest.append(
    save_histogram(
        [to_float(row.get("qual")) for row in annotated_variants],
        "Quality distribution",
        "QUAL",
        "Variant count",
        "quality_distribution.png",
        bins=10,
        color="#EDC948"
    )
)

write_tsv(
    OUTDIR / "plot_manifest.tsv",
    plot_manifest,
    ["plot", "path", "status", "description"]
)

plot_counts = {
    "total_plots": len(plot_manifest),
    "ok_plots": sum(1 for row in plot_manifest if row["status"] == "ok"),
    "missing_input_plots": sum(1 for row in plot_manifest if row["status"] != "ok")
}

summary_rows = [
    {"metric": "total_plots", "value": plot_counts["total_plots"]},
    {"metric": "ok_plots", "value": plot_counts["ok_plots"]},
    {"metric": "missing_input_plots", "value": plot_counts["missing_input_plots"]},
    {"metric": "annotated_variants", "value": len(annotated_variants)},
    {"metric": "ranked_variants", "value": len(ranked_variants)}
]

write_tsv(
    OUTDIR / "plot_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS" if plot_counts["missing_input_plots"] == 0 else "WARNING",
    "inputs": {
        "annotated_variants": str(ANNOTATED_VARIANTS),
        "variant_qc_manifest": str(QC_MANIFEST) if QC_MANIFEST.exists() else None,
        "prioritization_manifest": str(PRIORITIZATION_MANIFEST) if PRIORITIZATION_MANIFEST.exists() else None
    },
    "counts": plot_counts,
    "outputs": {
        "plot_dir": str(PLOT_DIR),
        "plot_manifest": str(OUTDIR / "plot_manifest.tsv"),
        "plot_summary": str(OUTDIR / "plot_summary.tsv")
    }
}

with (OUTDIR / "plot_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("VCF annotation plots complete.")
print(f"Plots created: {plot_counts['ok_plots']} / {plot_counts['total_plots']}")
print(f"Outputs written to: {OUTDIR}")