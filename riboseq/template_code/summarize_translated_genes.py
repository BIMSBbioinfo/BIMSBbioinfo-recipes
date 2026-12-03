#!/usr/bin/env python3
# language: python

import csv
import json
import math
import re
from pathlib import Path
from html import escape


OUTDIR = Path("summarize_translated_genes")
TABLEDIR = OUTDIR / "tables"
LISTDIR = OUTDIR / "gene_lists"
PLOTDIR = OUTDIR / "plots"

for directory in [OUTDIR, TABLEDIR, LISTDIR, PLOTDIR]:
    directory.mkdir(parents=True, exist_ok=True)

FDR_THRESHOLD = 0.05
MIN_MEAN_RPF = 10.0
MIN_HIGH_MEAN_RPF = 50.0
MIN_MAX_RPF = 20.0
MIN_DETECTED_FRACTION = 0.50
MIN_HIGH_DETECTED_FRACTION = 0.75
MIN_ABS_LOG2FC = 1.0


def first_existing(paths):
    for path in paths:
        p = Path(path)
        if p.exists():
            return p
    return None


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        return [dict(row) for row in reader]


def write_tsv(rows, path, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_gene_list(path, genes):
    genes = sorted(set(gene for gene in genes if gene))
    Path(path).write_text("\n".join(genes) + ("\n" if genes else ""), encoding="utf-8")


def as_float(value, default=None):
    try:
        if value is None:
            return default
        value = str(value).strip()
        if value == "" or value.lower() in {"na", "nan", "none", "null"}:
            return default
        return float(value)
    except Exception:
        return default


def median(values):
    values = sorted(v for v in values if v is not None and math.isfinite(v))
    if not values:
        return 0.0

    mid = len(values) // 2
    if len(values) % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def choose_col(rows, candidates):
    if not rows:
        return None

    columns = list(rows[0].keys())
    lowered = {col.lower(): col for col in columns}

    for candidate in candidates:
        if candidate in columns:
            return candidate
        if candidate.lower() in lowered:
            return lowered[candidate.lower()]

    return None


def numericish_column(rows, col):
    checked = 0

    for row in rows[:100]:
        raw = str(row.get(col, "")).strip()
        if raw == "":
            continue

        checked += 1
        if as_float(raw) is None:
            return False

    return checked > 0


def sanitize_name(value):
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))
    value = value.strip("_")
    return value if value else "contrast"


def read_count_matrix(path):
    rows = read_tsv(path)
    if not rows:
        raise SystemExit(f"Count matrix is empty or missing: {path}")

    feature_col = choose_col(rows, ["feature_id", "gene_id", "transcript_id", "id"])
    if feature_col is None:
        feature_col = list(rows[0].keys())[0]

    non_sample_cols = {
        feature_col,
        "gene_name",
        "gene_symbol",
        "symbol",
        "description",
        "chromosome",
        "seqnames",
        "start",
        "end",
        "strand",
        "biotype",
        "type",
    }

    sample_cols = [
        col for col in rows[0].keys()
        if col not in non_sample_cols and numericish_column(rows, col)
    ]

    if not sample_cols:
        raise SystemExit(f"No numeric sample columns detected in count matrix: {path}")

    matrix = {}
    annotations = {}

    for row in rows:
        feature_id = str(row.get(feature_col, "")).strip()
        if not feature_id:
            continue

        annotations[feature_id] = {
            key: row.get(key, "")
            for key in row
            if key not in sample_cols
        }

        matrix[feature_id] = {}
        for sample in sample_cols:
            value = as_float(row.get(sample), 0.0)
            matrix[feature_id][sample] = 0.0 if value is None else value

    return {
        "path": str(path),
        "features": list(matrix.keys()),
        "samples": sample_cols,
        "matrix": matrix,
        "annotations": annotations,
    }


def condition_map_from_coldata(path):
    rows = read_tsv(path) if path else []
    if not rows:
        return {}

    sample_col = choose_col(rows, ["sample", "sample_id", "name"])
    condition_col = choose_col(rows, ["condition", "sample_type", "group", "treatment"])

    if sample_col is None or condition_col is None:
        return {}

    mapping = {}
    for row in rows:
        sample = str(row.get(sample_col, "")).strip()
        condition = str(row.get(condition_col, "")).strip()
        if sample and condition:
            mapping[sample] = condition

    return mapping


def confidence(mean_rpf, max_rpf, detected_fraction):
    if mean_rpf >= MIN_HIGH_MEAN_RPF and detected_fraction >= MIN_HIGH_DETECTED_FRACTION:
        return "high"
    if mean_rpf >= MIN_MEAN_RPF and detected_fraction >= MIN_DETECTED_FRACTION:
        return "moderate"
    if max_rpf >= MIN_MAX_RPF and detected_fraction >= MIN_DETECTED_FRACTION:
        return "moderate"
    if max_rpf > 0:
        return "low"
    return "not_detected"


def format_evidence(items):
    if not items:
        return ""

    parts = []
    for item in items:
        padj = item.get("padj")
        padj_text = "NA" if padj is None else f"{padj:.3g}"
        parts.append(
            f"{item.get('contrast', '')}:{item.get('direction', '')}"
            f"(effect={item.get('effect', 0.0):.3g};padj={padj_text})"
        )

    return ";".join(parts)


def collect_current_differential_occupancy():
    """
    Matches the actual upstream node layout:

      differential_ribosome_occupancy/contrast_summary.tsv
      differential_ribosome_occupancy/<contrast_name>/deseq2_ribosome_occupancy_results.tsv
      differential_ribosome_occupancy/<contrast_name>/significant_ribosome_occupancy_results.tsv

    It deliberately does not require a differential_ribosome_occupancy/contrasts/ folder.
    """
    out = {}
    summary_path = Path("differential_ribosome_occupancy/contrast_summary.tsv")
    contrast_rows = read_tsv(summary_path)

    result_specs = []

    if contrast_rows:
        for row in contrast_rows:
            contrast_name = str(row.get("contrast_name", "")).strip()
            if not contrast_name:
                continue

            results_path = Path(str(row.get("results", "")).strip())
            significant_path = Path(str(row.get("significant_results", "")).strip())

            if not results_path.exists():
                fallback = Path("differential_ribosome_occupancy") / sanitize_name(contrast_name) / "deseq2_ribosome_occupancy_results.tsv"
                results_path = fallback

            if not significant_path.exists():
                fallback = Path("differential_ribosome_occupancy") / sanitize_name(contrast_name) / "significant_ribosome_occupancy_results.tsv"
                significant_path = fallback

            result_specs.append({
                "contrast": contrast_name,
                "results_path": results_path,
                "significant_path": significant_path,
            })
    else:
        for results_path in sorted(Path("differential_ribosome_occupancy").glob("*/deseq2_ribosome_occupancy_results.tsv")):
            contrast_name = results_path.parent.name
            result_specs.append({
                "contrast": contrast_name,
                "results_path": results_path,
                "significant_path": results_path.parent / "significant_ribosome_occupancy_results.tsv",
            })

    for spec in result_specs:
        contrast = spec["contrast"]
        rows = read_tsv(spec["results_path"])
        if not rows:
            continue

        gene_col = choose_col(rows, ["gene_id", "feature_id", "id"])
        effect_col = choose_col(rows, ["log2FoldChange", "deseq2_log2FoldChange", "log2_fold_change"])
        padj_col = choose_col(rows, ["padj", "deseq2_padj", "adjusted_pvalue", "fdr"])

        if gene_col is None or effect_col is None:
            continue

        significant_genes_from_file = set()
        significant_rows = read_tsv(spec["significant_path"])

        if significant_rows:
            sig_gene_col = choose_col(significant_rows, ["gene_id", "feature_id", "id"])
            if sig_gene_col:
                significant_genes_from_file = {
                    str(row.get(sig_gene_col, "")).strip()
                    for row in significant_rows
                    if str(row.get(sig_gene_col, "")).strip()
                }

        for row in rows:
            gene = str(row.get(gene_col, "")).strip()
            if not gene:
                continue

            effect = as_float(row.get(effect_col))
            padj = as_float(row.get(padj_col)) if padj_col else None

            if effect is None:
                continue

            significant_by_threshold = (
                padj is not None
                and padj < FDR_THRESHOLD
                and abs(effect) >= MIN_ABS_LOG2FC
            )

            significant = significant_by_threshold or gene in significant_genes_from_file
            direction = "up" if effect > 0 else "down" if effect < 0 else "flat"

            item = {
                "contrast": contrast,
                "effect": effect,
                "padj": padj,
                "significant": significant,
                "direction": direction,
                "source": str(spec["results_path"]),
            }

            out.setdefault(gene, []).append(item)

    best = {}
    for gene, items in out.items():
        ranked = sorted(
            items,
            key=lambda item: (
                item["padj"] is None,
                item["padj"] if item["padj"] is not None else 1.0,
                -abs(item["effect"]),
            ),
        )

        best[gene] = {
            "best": ranked[0],
            "all": items,
            "significant": [item for item in items if item["significant"]],
        }

    return best


def collect_translation_efficiency():
    """
    Optional. Current TE node writes:
      translation_efficiency_analysis/contrasts/<contrast>/translation_efficiency_results.tsv
    """
    out = {}

    result_files = sorted(
        Path("translation_efficiency_analysis/contrasts").glob("*/translation_efficiency_results.tsv")
    )

    for result_file in result_files:
        contrast = result_file.parent.name
        rows = read_tsv(result_file)
        if not rows:
            continue

        gene_col = choose_col(rows, ["feature_id", "gene_id", "id"])
        effect_col = choose_col(rows, ["delta_log2_te", "deseq2_log2FoldChange", "log2FoldChange"])
        padj_col = choose_col(rows, ["deseq2_padj", "te_padj", "padj", "adjusted_pvalue", "fdr"])

        if gene_col is None or effect_col is None:
            continue

        for row in rows:
            gene = str(row.get(gene_col, "")).strip()
            if not gene:
                continue

            effect = as_float(row.get(effect_col))
            padj = as_float(row.get(padj_col)) if padj_col else None

            if effect is None:
                continue

            significant = (
                padj is not None
                and padj < FDR_THRESHOLD
                and abs(effect) >= MIN_ABS_LOG2FC
            )

            direction = "up" if effect > 0 else "down" if effect < 0 else "flat"

            item = {
                "contrast": contrast,
                "effect": effect,
                "padj": padj,
                "significant": significant,
                "direction": direction,
                "source": str(result_file),
            }

            out.setdefault(gene, []).append(item)

    best = {}
    for gene, items in out.items():
        ranked = sorted(
            items,
            key=lambda item: (
                item["padj"] is None,
                item["padj"] if item["padj"] is not None else 1.0,
                -abs(item["effect"]),
            ),
        )

        best[gene] = {
            "best": ranked[0],
            "all": items,
            "significant": [item for item in items if item["significant"]],
        }

    return best


def svg_empty(path, title, message):
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="900" height="260" viewBox="0 0 900 260">
<rect width="100%" height="100%" fill="white"/>
<text x="35" y="50" font-family="Arial" font-size="22" font-weight="700">{escape(title)}</text>
<text x="35" y="105" font-family="Arial" font-size="15">{escape(message)}</text>
</svg>
"""
    Path(path).write_text(svg, encoding="utf-8")


def svg_bar(path, title, data, xlabel):
    data = [(str(label), as_float(value, 0.0)) for label, value in data]
    data = [(label, value) for label, value in data if value is not None]

    if not data:
        svg_empty(path, title, "No data available.")
        return

    width = 1100
    left = 250
    right = 80
    top = 80
    bar_h = 22
    gap = 8
    height = max(320, top + len(data) * (bar_h + gap) + 70)
    plot_w = width - left - right
    max_value = max(value for _, value in data) or 1.0

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#222}.title{font-size:22px;font-weight:700}.small{font-size:11px;fill:#555}.label{font-size:12px}</style>',
        f'<text class="title" x="35" y="45">{escape(title)}</text>',
        f'<text class="small" x="{left}" y="{height - 24}">{escape(xlabel)}</text>',
        f'<line x1="{left}" y1="{height - 58}" x2="{width - right}" y2="{height - 58}" stroke="#333"/>',
    ]

    for i, (label, value) in enumerate(data):
        y = top + i * (bar_h + gap)
        w = (value / max_value) * plot_w
        lines.append(f'<text class="label" x="35" y="{y + 16}">{escape(label[:36])}</text>')
        lines.append(f'<rect x="{left}" y="{y}" width="{w:.2f}" height="{bar_h}" fill="#3B75AF"/>')
        lines.append(f'<text class="small" x="{left + w + 7:.2f}" y="{y + 15}">{value:.3g}</text>')

    lines.append("</svg>")
    Path(path).write_text("\n".join(lines), encoding="utf-8")


rpf_path = first_existing([
    "normalize_rpf_counts/riboseq/riboseq_normalized_counts.tsv",
    "validate_rpf_count_data/riboseq_rpf_counts.tsv",
    "build_rpf_count_matrix/riboseq_rpf_counts.tsv",
])

if rpf_path is None:
    raise SystemExit("No RPF count matrix found. Expected normalized RPF counts or validated raw RPF counts.")

coldata_path = first_existing([
    "validate_rpf_count_data/riboseq_coldata.tsv",
    "build_rpf_count_matrix/riboseq_coldata.tsv",
    "prepare_sample_metadata/riboseq_coldata.tsv",
    "prepare_sample_metadata/coldata.tsv",
])

gene_metadata_path = first_existing([
    "validate_rpf_count_data/gene_metadata.tsv",
    "build_rpf_count_matrix/gene_metadata.tsv",
])

rpf = read_count_matrix(rpf_path)
condition_by_sample = condition_map_from_coldata(coldata_path)

occupancy = collect_current_differential_occupancy()
te = collect_translation_efficiency()

gene_metadata = {}
if gene_metadata_path is not None:
    for row in read_tsv(gene_metadata_path):
        gene_col = choose_col([row], ["feature_id", "gene_id", "id"])
        if gene_col:
            gene_id = str(row.get(gene_col, "")).strip()
            if gene_id:
                gene_metadata[gene_id] = row

summary_rows = []
condition_rows = []

for gene in rpf["features"]:
    values = [rpf["matrix"][gene][sample] for sample in rpf["samples"]]
    detected = sum(1 for value in values if value > 0)
    detected_fraction = detected / len(values) if values else 0.0
    mean_rpf = sum(values) / len(values) if values else 0.0
    median_rpf = median(values)
    max_rpf = max(values) if values else 0.0

    translation_confidence = confidence(mean_rpf, max_rpf, detected_fraction)
    translated = translation_confidence in {"high", "moderate"}

    annotation = {}
    annotation.update(rpf["annotations"].get(gene, {}))
    annotation.update(gene_metadata.get(gene, {}))

    gene_name = (
        annotation.get("gene_name")
        or annotation.get("gene_symbol")
        or annotation.get("symbol")
        or gene
    )

    occ = occupancy.get(gene, {})
    occ_best = occ.get("best", {})
    occ_sig = occ.get("significant", [])

    te_item = te.get(gene, {})
    te_best = te_item.get("best", {})
    te_sig = te_item.get("significant", [])

    evidence_tags = []
    if translated:
        evidence_tags.append("rpf_detected")
    if occ_sig:
        evidence_tags.append("differential_ribosome_occupancy")
    if te_sig:
        evidence_tags.append("differential_translation_efficiency")

    row = {
        "feature_id": gene,
        "gene_name": gene_name,
        "mean_normalized_rpf": f"{mean_rpf:.6g}",
        "median_normalized_rpf": f"{median_rpf:.6g}",
        "max_normalized_rpf": f"{max_rpf:.6g}",
        "detected_samples": detected,
        "sample_count": len(values),
        "detected_fraction": f"{detected_fraction:.6g}",
        "translation_confidence": translation_confidence,
        "is_translated": "yes" if translated else "no",
        "is_differential_occupancy": "yes" if occ_sig else "no",
        "best_occupancy_contrast": occ_best.get("contrast", ""),
        "best_occupancy_log2fc": "" if "effect" not in occ_best else f"{occ_best['effect']:.6g}",
        "best_occupancy_padj": "" if occ_best.get("padj") is None else f"{occ_best['padj']:.6g}",
        "occupancy_direction": occ_best.get("direction", ""),
        "differential_occupancy_evidence": format_evidence(occ_sig),
        "is_differential_te": "yes" if te_sig else "no",
        "best_te_contrast": te_best.get("contrast", ""),
        "best_te_delta_log2te": "" if "effect" not in te_best else f"{te_best['effect']:.6g}",
        "best_te_padj": "" if te_best.get("padj") is None else f"{te_best['padj']:.6g}",
        "te_direction": te_best.get("direction", ""),
        "differential_te_evidence": format_evidence(te_sig),
        "combined_evidence": ";".join(evidence_tags),
    }

    summary_rows.append(row)

    condition_groups = {}
    for sample in rpf["samples"]:
        condition = condition_by_sample.get(sample, "unknown")
        condition_groups.setdefault(condition, []).append(rpf["matrix"][gene][sample])

    for condition, condition_values in condition_groups.items():
        condition_mean = sum(condition_values) / len(condition_values) if condition_values else 0.0
        condition_detected = sum(1 for value in condition_values if value > 0)
        condition_fraction = condition_detected / len(condition_values) if condition_values else 0.0

        condition_rows.append({
            "feature_id": gene,
            "gene_name": gene_name,
            "condition": condition,
            "mean_normalized_rpf": f"{condition_mean:.6g}",
            "detected_samples": condition_detected,
            "sample_count": len(condition_values),
            "detected_fraction": f"{condition_fraction:.6g}",
            "translation_confidence": confidence(
                condition_mean,
                max(condition_values) if condition_values else 0.0,
                condition_fraction,
            ),
        })

summary_rows.sort(
    key=lambda row: (
        row["is_translated"] != "yes",
        -as_float(row["mean_normalized_rpf"], 0.0),
        row["feature_id"],
    )
)

translated_rank = 1
for row in summary_rows:
    if row["is_translated"] == "yes":
        row["translated_gene_rank"] = translated_rank
        translated_rank += 1
    else:
        row["translated_gene_rank"] = ""

fieldnames = [
    "feature_id",
    "gene_name",
    "translated_gene_rank",
    "mean_normalized_rpf",
    "median_normalized_rpf",
    "max_normalized_rpf",
    "detected_samples",
    "sample_count",
    "detected_fraction",
    "translation_confidence",
    "is_translated",
    "is_differential_occupancy",
    "best_occupancy_contrast",
    "best_occupancy_log2fc",
    "best_occupancy_padj",
    "occupancy_direction",
    "differential_occupancy_evidence",
    "is_differential_te",
    "best_te_contrast",
    "best_te_delta_log2te",
    "best_te_padj",
    "te_direction",
    "differential_te_evidence",
    "combined_evidence",
]

translated_rows = [row for row in summary_rows if row["is_translated"] == "yes"]
high_rows = [row for row in summary_rows if row["translation_confidence"] == "high"]
diff_occ_rows = [row for row in summary_rows if row["is_differential_occupancy"] == "yes"]
diff_te_rows = [row for row in summary_rows if row["is_differential_te"] == "yes"]
diff_translated_rows = [
    row for row in summary_rows
    if row["is_differential_occupancy"] == "yes" or row["is_differential_te"] == "yes"
]

write_tsv(summary_rows, OUTDIR / "translated_gene_summary.tsv", fieldnames)
write_tsv(translated_rows, OUTDIR / "translated_genes.tsv", fieldnames)
write_tsv(high_rows, OUTDIR / "high_confidence_translated_genes.tsv", fieldnames)
write_tsv(diff_translated_rows, OUTDIR / "differentially_translated_genes.tsv", fieldnames)
write_tsv(summary_rows[:50], TABLEDIR / "top_translated_genes.tsv", fieldnames)
write_tsv(condition_rows, TABLEDIR / "condition_gene_rpf_summary.tsv")

write_gene_list(LISTDIR / "translated_gene_ids.txt", [row["feature_id"] for row in translated_rows])
write_gene_list(LISTDIR / "high_confidence_translated_gene_ids.txt", [row["feature_id"] for row in high_rows])
write_gene_list(LISTDIR / "differential_occupancy_gene_ids.txt", [row["feature_id"] for row in diff_occ_rows])
write_gene_list(LISTDIR / "differential_te_gene_ids.txt", [row["feature_id"] for row in diff_te_rows])
write_gene_list(LISTDIR / "differentially_translated_gene_ids.txt", [row["feature_id"] for row in diff_translated_rows])

pathway_rows = []
for row in summary_rows:
    score = as_float(row["mean_normalized_rpf"], 0.0)

    if row["is_differential_occupancy"] == "yes":
        score += 1000
    if row["is_differential_te"] == "yes":
        score += 1000

    pathway_rows.append({
        "feature_id": row["feature_id"],
        "gene_name": row["gene_name"],
        "score": f"{score:.6g}",
        "is_translated": row["is_translated"],
        "is_differential_occupancy": row["is_differential_occupancy"],
        "is_differential_te": row["is_differential_te"],
    })

write_tsv(
    pathway_rows,
    OUTDIR / "genes_for_pathway_enrichment.tsv",
    ["feature_id", "gene_name", "score", "is_translated", "is_differential_occupancy", "is_differential_te"],
)

confidence_counts = {}
for row in summary_rows:
    confidence_counts[row["translation_confidence"]] = confidence_counts.get(row["translation_confidence"], 0) + 1

condition_counts = {}
for row in condition_rows:
    if row["translation_confidence"] in {"high", "moderate"}:
        condition_counts[row["condition"]] = condition_counts.get(row["condition"], 0) + 1

metrics = [
    {"metric": "input_rpf_count_matrix", "value": str(rpf_path)},
    {"metric": "sample_count", "value": len(rpf["samples"])},
    {"metric": "gene_count", "value": len(summary_rows)},
    {"metric": "translated_gene_count", "value": len(translated_rows)},
    {"metric": "high_confidence_translated_gene_count", "value": len(high_rows)},
    {"metric": "differential_occupancy_gene_count", "value": len(diff_occ_rows)},
    {"metric": "differential_te_gene_count", "value": len(diff_te_rows)},
    {"metric": "differentially_translated_gene_count", "value": len(diff_translated_rows)},
    {"metric": "min_mean_normalized_rpf", "value": MIN_MEAN_RPF},
    {"metric": "min_detected_fraction", "value": MIN_DETECTED_FRACTION},
    {"metric": "fdr_threshold", "value": FDR_THRESHOLD},
]

write_tsv(metrics, OUTDIR / "translated_gene_metrics.tsv", ["metric", "value"])

thresholds = {
    "fdr_threshold": FDR_THRESHOLD,
    "min_mean_normalized_rpf": MIN_MEAN_RPF,
    "min_high_mean_normalized_rpf": MIN_HIGH_MEAN_RPF,
    "min_max_normalized_rpf": MIN_MAX_RPF,
    "min_detected_fraction": MIN_DETECTED_FRACTION,
    "min_high_detected_fraction": MIN_HIGH_DETECTED_FRACTION,
    "min_abs_log2fc_for_differential_evidence": MIN_ABS_LOG2FC,
    "differential_occupancy_layout": "differential_ribosome_occupancy/<contrast_name>/deseq2_ribosome_occupancy_results.tsv",
}

with (OUTDIR / "summary_thresholds.json").open("w", encoding="utf-8") as fh:
    json.dump(thresholds, fh, indent=2)

svg_bar(
    PLOTDIR / "top_translated_genes.svg",
    "Top Translated Genes by Mean Normalized RPF",
    [(row["gene_name"], row["mean_normalized_rpf"]) for row in translated_rows[:25]],
    "Mean normalized RPF",
)

svg_bar(
    PLOTDIR / "translation_confidence_counts.svg",
    "Translation Confidence Categories",
    sorted(confidence_counts.items()),
    "Gene count",
)

svg_bar(
    PLOTDIR / "condition_translated_gene_counts.svg",
    "Translated Genes by Condition",
    sorted(condition_counts.items()),
    "Translated gene count",
)

manifest = []
for path in sorted(OUTDIR.rglob("*")):
    if path.is_file():
        manifest.append({
            "path": str(path),
            "exists": True,
            "size_bytes": path.stat().st_size,
        })

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Summarize Translated Genes</title>
  <style>
    body {{ font-family: Arial, Helvetica, sans-serif; margin: 32px; color: #222; }}
    h1 {{ margin-bottom: 0.2rem; }}
    section {{ margin: 28px 0; }}
    code {{ background: #f5f5f5; padding: 2px 4px; }}
    img {{ max-width: 100%; border: 1px solid #ddd; background: white; }}
  </style>
</head>
<body>
  <h1>Summarize Translated Genes</h1>
  <p>Input RPF matrix: <code>{escape(str(rpf_path))}</code></p>
  <p>Differential occupancy source: <code>differential_ribosome_occupancy/&lt;contrast_name&gt;/deseq2_ribosome_occupancy_results.tsv</code></p>

  <h2>Summary</h2>
  <ul>
    <li>Total genes: {len(summary_rows)}</li>
    <li>Translated genes: {len(translated_rows)}</li>
    <li>High-confidence translated genes: {len(high_rows)}</li>
    <li>Differential ribosome occupancy genes: {len(diff_occ_rows)}</li>
    <li>Differential translation-efficiency genes: {len(diff_te_rows)}</li>
    <li>Differentially translated genes: {len(diff_translated_rows)}</li>
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="translated_gene_summary.tsv">All translated-gene summary rows</a></li>
    <li><a href="translated_genes.tsv">Translated genes</a></li>
    <li><a href="high_confidence_translated_genes.tsv">High-confidence translated genes</a></li>
    <li><a href="differentially_translated_genes.tsv">Differentially translated genes</a></li>
    <li><a href="genes_for_pathway_enrichment.tsv">Genes for pathway enrichment</a></li>
    <li><a href="translated_gene_metrics.tsv">Summary metrics</a></li>
    <li><a href="output_manifest.json">Output manifest</a></li>
  </ul>

  <h2>Gene Lists</h2>
  <ul>
    <li><a href="gene_lists/translated_gene_ids.txt">Translated gene IDs</a></li>
    <li><a href="gene_lists/high_confidence_translated_gene_ids.txt">High-confidence translated gene IDs</a></li>
    <li><a href="gene_lists/differential_occupancy_gene_ids.txt">Differential occupancy gene IDs</a></li>
    <li><a href="gene_lists/differential_te_gene_ids.txt">Differential TE gene IDs</a></li>
    <li><a href="gene_lists/differentially_translated_gene_ids.txt">Differentially translated gene IDs</a></li>
  </ul>

  <section>
    <h2>Top Translated Genes</h2>
    <img src="plots/top_translated_genes.svg">
  </section>

  <section>
    <h2>Translation Confidence</h2>
    <img src="plots/translation_confidence_counts.svg">
  </section>

  <section>
    <h2>Condition Summary</h2>
    <img src="plots/condition_translated_gene_counts.svg">
  </section>
</body>
</html>
"""

(OUTDIR / "report_index.html").write_text(html, encoding="utf-8")

print(f"Summarized translated genes: {OUTDIR / 'report_index.html'}")
print(f"Translated genes: {len(translated_rows)}")
print(f"High-confidence translated genes: {len(high_rows)}")
print(f"Differential ribosome occupancy genes: {len(diff_occ_rows)}")
print(f"Differential TE genes: {len(diff_te_rows)}")
print(f"Differentially translated genes: {len(diff_translated_rows)}")