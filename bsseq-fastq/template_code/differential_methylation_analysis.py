#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


VALIDATED_DIR = Path("validate_methylation_count_data")
OUTDIR = Path("differential_methylation_analysis")

METHYLATED_COUNTS = VALIDATED_DIR / "validated_methylated_counts_matrix.tsv"
UNMETHYLATED_COUNTS = VALIDATED_DIR / "validated_unmethylated_counts_matrix.tsv"
PERCENT_MATRIX = VALIDATED_DIR / "validated_percent_methylation_matrix.tsv"
CYTOSINE_ANNOTATION = VALIDATED_DIR / "validated_cytosine_annotation.tsv"
COLDATA = VALIDATED_DIR / "coldata.tsv"
CONTRASTS = VALIDATED_DIR / "contrasts.tsv"

FDR_THRESHOLD = 0.05
MIN_ABS_DELTA_PERCENT = 20.0
MIN_GROUP_COVERAGE = 10
DMR_MAX_GAP = 500
DMR_MIN_CYTOSINES = 2

OUTDIR.mkdir(parents=True, exist_ok=True)


def sanitize_name(value):
    value = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in str(value))
    value = value.strip("_")
    return value or "contrast"


def read_tsv(path):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")
        rows = [dict(row) for row in reader if any((v or "").strip() for v in row.values())]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def parse_float(value, label):
    try:
        return float(value)
    except Exception:
        raise SystemExit(f"Non-numeric value in {label}: {value}")


def read_matrix(path, id_column="cytosine_id"):
    fieldnames, rows = read_tsv(path)

    if id_column not in fieldnames:
        raise SystemExit(f"{path} must contain column '{id_column}'")

    sample_columns = [col for col in fieldnames if col != id_column]
    if not sample_columns:
        raise SystemExit(f"{path} contains no sample columns")

    matrix = {}
    for row_number, row in enumerate(rows, start=2):
        cytosine_id = (row.get(id_column) or "").strip()
        if not cytosine_id:
            raise SystemExit(f"Missing cytosine_id at row {row_number} in {path}")
        if cytosine_id in matrix:
            raise SystemExit(f"Duplicate cytosine_id in {path}: {cytosine_id}")

        values = {}
        for sample in sample_columns:
            value = parse_float(row.get(sample, ""), f"{path}:{sample}:{cytosine_id}")
            if value < 0:
                raise SystemExit(f"Negative value in {path}:{sample}:{cytosine_id}")
            values[sample] = value

        matrix[cytosine_id] = values

    return sample_columns, matrix


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_two_sided(a, b, c, d):
    a = int(round(a))
    b = int(round(b))
    c = int(round(c))
    d = int(round(d))

    if min(a, b, c, d) < 0:
        return None

    row1 = a + b
    row2 = c + d
    col1 = a + c
    total = row1 + row2

    if row1 == 0 or row2 == 0 or col1 == 0 or col1 == total:
        return None

    min_x = max(0, col1 - row2)
    max_x = min(row1, col1)

    def log_prob(x):
        return log_choose(row1, x) + log_choose(row2, col1 - x) - log_choose(total, col1)

    observed_logp = log_prob(a)
    p_value = 0.0

    for x in range(min_x, max_x + 1):
        lp = log_prob(x)
        if lp <= observed_logp + 1e-12:
            p_value += math.exp(lp)

    return min(1.0, max(0.0, p_value))


def benjamini_hochberg(pvalues):
    adjusted = [None] * len(pvalues)
    indexed = [(i, p) for i, p in enumerate(pvalues) if p is not None and not math.isnan(p)]

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    running_min = 1.0

    for rank_from_end, (idx, pvalue) in enumerate(reversed(indexed), start=1):
        rank = m - rank_from_end + 1
        adj = min(1.0, pvalue * m / rank)
        running_min = min(running_min, adj)
        adjusted[idx] = running_min

    return adjusted


def safe_log2_odds_ratio(num_m, num_u, den_m, den_u):
    numerator_odds = (num_m + 0.5) / (num_u + 0.5)
    denominator_odds = (den_m + 0.5) / (den_u + 0.5)
    return math.log2(numerator_odds / denominator_odds)


def format_number(value, digits=6):
    if value is None:
        return ""
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return ""
        return f"{value:.{digits}g}"
    return str(value)


def load_coldata():
    fieldnames, rows = read_tsv(COLDATA)

    if "sample" not in fieldnames:
        raise SystemExit("coldata.tsv must contain a 'sample' column")

    clean_rows = []
    seen = set()

    for row_number, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        if not sample:
            raise SystemExit(f"Missing sample ID in coldata row {row_number}")
        if sample in seen:
            raise SystemExit(f"Duplicate sample in coldata: {sample}")
        seen.add(sample)

        clean = {key: (row.get(key) or "").strip() for key in fieldnames}
        clean["sample"] = sample
        clean_rows.append(clean)

    return fieldnames, clean_rows


def load_contrasts():
    fieldnames, rows = read_tsv(CONTRASTS)
    required = {"contrast_name", "variable", "numerator", "denominator"}
    missing = required - set(fieldnames)

    if missing:
        raise SystemExit("contrasts.tsv missing columns: " + ", ".join(sorted(missing)))

    clean_rows = []
    for row_number, row in enumerate(rows, start=2):
        clean = {
            "contrast_name": (row.get("contrast_name") or "").strip(),
            "variable": (row.get("variable") or "").strip(),
            "numerator": (row.get("numerator") or "").strip(),
            "denominator": (row.get("denominator") or "").strip(),
        }

        if not all(clean.values()):
            raise SystemExit(f"Incomplete contrast definition at row {row_number}")

        clean_rows.append(clean)

    if not clean_rows:
        raise SystemExit("No contrasts found in contrasts.tsv")

    return clean_rows


def load_annotation():
    fieldnames, rows = read_tsv(CYTOSINE_ANNOTATION)

    if "cytosine_id" not in fieldnames:
        raise SystemExit("validated_cytosine_annotation.tsv must contain cytosine_id")

    annotation = {}
    for row in rows:
        cytosine_id = (row.get("cytosine_id") or "").strip()
        if cytosine_id:
            annotation[cytosine_id] = row

    return annotation


def svg_scatter(path, rows, title, x_key, y_key, color_key=None, x_label="", y_label=""):
    width = 900
    height = 650
    margin_left = 90
    margin_right = 40
    margin_top = 70
    margin_bottom = 80

    points = []
    for row in rows:
        try:
            x = float(row[x_key])
            y = float(row[y_key])
        except Exception:
            continue
        if math.isfinite(x) and math.isfinite(y):
            points.append((x, y, row))

    if not points:
        path.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
            f'<text x="30" y="40">{html.escape(title)}: no plottable points</text></svg>',
            encoding="utf-8"
        )
        return

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]

    x_min = min(xs)
    x_max = max(xs)
    y_min = min(ys)
    y_max = max(ys)

    if x_min == x_max:
        x_min -= 1
        x_max += 1
    if y_min == y_max:
        y_min -= 1
        y_max += 1

    def sx(x):
        return margin_left + (x - x_min) / (x_max - x_min) * (width - margin_left - margin_right)

    def sy(y):
        return height - margin_bottom - (y - y_min) / (y_max - y_min) * (height - margin_top - margin_bottom)

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="32" text-anchor="middle" font-size="22" font-family="Arial">{html.escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{height - margin_bottom}" x2="{width - margin_right}" y2="{height - margin_bottom}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{height - margin_bottom}" stroke="#333"/>',
        f'<text x="{width / 2}" y="{height - 25}" text-anchor="middle" font-size="15" font-family="Arial">{html.escape(x_label or x_key)}</text>',
        f'<text x="24" y="{height / 2}" text-anchor="middle" font-size="15" font-family="Arial" transform="rotate(-90 24 {height / 2})">{html.escape(y_label or y_key)}</text>',
    ]

    for tick in range(6):
        x_value = x_min + tick * (x_max - x_min) / 5
        y_value = y_min + tick * (y_max - y_min) / 5
        x_pos = sx(x_value)
        y_pos = sy(y_value)

        elements.append(f'<line x1="{x_pos:.1f}" y1="{height - margin_bottom}" x2="{x_pos:.1f}" y2="{height - margin_bottom + 6}" stroke="#333"/>')
        elements.append(f'<text x="{x_pos:.1f}" y="{height - margin_bottom + 24}" text-anchor="middle" font-size="11" font-family="Arial">{x_value:.2g}</text>')

        elements.append(f'<line x1="{margin_left - 6}" y1="{y_pos:.1f}" x2="{margin_left}" y2="{y_pos:.1f}" stroke="#333"/>')
        elements.append(f'<text x="{margin_left - 10}" y="{y_pos + 4:.1f}" text-anchor="end" font-size="11" font-family="Arial">{y_value:.2g}</text>')

    for x, y, row in points:
        significant = str(row.get(color_key or "significant", "")).lower() == "yes"
        color = "#c62828" if significant else "#4c78a8"
        radius = 4 if significant else 3
        elements.append(
            f'<circle cx="{sx(x):.2f}" cy="{sy(y):.2f}" r="{radius}" fill="{color}" opacity="0.75"/>'
        )

    elements.append("</svg>")
    path.write_text("\n".join(elements), encoding="utf-8")


def svg_histogram(path, values, title, x_label):
    width = 900
    height = 650
    margin_left = 80
    margin_right = 40
    margin_top = 70
    margin_bottom = 80

    clean_values = [v for v in values if v is not None and math.isfinite(v)]

    if not clean_values:
        path.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
            f'<text x="30" y="40">{html.escape(title)}: no values</text></svg>',
            encoding="utf-8"
        )
        return

    v_min = min(clean_values)
    v_max = max(clean_values)

    if v_min == v_max:
        v_min -= 1
        v_max += 1

    bins = 30
    counts = [0] * bins

    for value in clean_values:
        idx = int((value - v_min) / (v_max - v_min) * bins)
        idx = min(bins - 1, max(0, idx))
        counts[idx] += 1

    max_count = max(counts) if counts else 1
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_width = plot_width / bins

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="32" text-anchor="middle" font-size="22" font-family="Arial">{html.escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{height - margin_bottom}" x2="{width - margin_right}" y2="{height - margin_bottom}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{height - margin_bottom}" stroke="#333"/>',
        f'<text x="{width / 2}" y="{height - 25}" text-anchor="middle" font-size="15" font-family="Arial">{html.escape(x_label)}</text>',
    ]

    for i, count in enumerate(counts):
        bar_height = 0 if max_count == 0 else count / max_count * plot_height
        x = margin_left + i * bar_width
        y = height - margin_bottom - bar_height
        elements.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{max(1, bar_width - 1):.2f}" height="{bar_height:.2f}" fill="#4c78a8" opacity="0.8"/>'
        )

    for tick in range(6):
        x_value = v_min + tick * (v_max - v_min) / 5
        x_pos = margin_left + tick * plot_width / 5
        elements.append(f'<line x1="{x_pos:.1f}" y1="{height - margin_bottom}" x2="{x_pos:.1f}" y2="{height - margin_bottom + 6}" stroke="#333"/>')
        elements.append(f'<text x="{x_pos:.1f}" y="{height - margin_bottom + 24}" text-anchor="middle" font-size="11" font-family="Arial">{x_value:.2g}</text>')

    elements.append("</svg>")
    path.write_text("\n".join(elements), encoding="utf-8")


def build_dmr_candidates(rows):
    significant_rows = []
    for row in rows:
        if row.get("significant") != "yes":
            continue
        try:
            start = int(float(row.get("start", "")))
            end = int(float(row.get("end", "")))
        except Exception:
            continue

        direction = "hypermethylated" if float(row["delta_percent_methylation"]) > 0 else "hypomethylated"
        significant_rows.append({
            **row,
            "_start": start,
            "_end": end,
            "_direction": direction,
        })

    significant_rows.sort(key=lambda r: (r.get("contig", ""), r["_start"], r["_end"]))

    regions = []
    current = []

    def flush():
        if not current:
            return

        cytosine_count = len(current)
        deltas = [float(r["delta_percent_methylation"]) for r in current]
        pvalues = [float(r["pvalue"]) for r in current if r.get("pvalue") not in ("", None)]
        padj_values = [float(r["padj"]) for r in current if r.get("padj") not in ("", None)]

        region = {
            "region_id": f'{current[0]["contig"]}:{current[0]["_start"]}-{current[-1]["_end"]}',
            "contig": current[0]["contig"],
            "start": current[0]["_start"],
            "end": current[-1]["_end"],
            "direction": current[0]["_direction"],
            "cytosine_count": cytosine_count,
            "mean_delta_percent_methylation": sum(deltas) / len(deltas),
            "min_pvalue": min(pvalues) if pvalues else "",
            "min_padj": min(padj_values) if padj_values else "",
            "candidate_class": "multi_cytosine_dmr" if cytosine_count >= DMR_MIN_CYTOSINES else "single_cytosine_site",
            "cytosines": ",".join(r["cytosine_id"] for r in current),
        }
        regions.append(region)

    for row in significant_rows:
        if not current:
            current = [row]
            continue

        prev = current[-1]
        same_contig = row.get("contig") == prev.get("contig")
        same_direction = row["_direction"] == prev["_direction"]
        close_enough = row["_start"] - prev["_end"] <= DMR_MAX_GAP

        if same_contig and same_direction and close_enough:
            current.append(row)
        else:
            flush()
            current = [row]

    flush()

    return regions


meth_samples, methylated_matrix = read_matrix(METHYLATED_COUNTS)
unmeth_samples, unmethylated_matrix = read_matrix(UNMETHYLATED_COUNTS)
percent_samples, percent_matrix = read_matrix(PERCENT_MATRIX)
annotation = load_annotation()
coldata_fields, coldata_rows = load_coldata()
contrasts = load_contrasts()

if meth_samples != unmeth_samples:
    raise SystemExit("Methylated and unmethylated count matrices have different sample columns")

if meth_samples != percent_samples:
    raise SystemExit("Percent methylation matrix sample columns do not match count matrices")

if set(methylated_matrix) != set(unmethylated_matrix):
    raise SystemExit("Methylated and unmethylated count matrices contain different cytosines")

coldata_samples = [row["sample"] for row in coldata_rows]
missing_from_counts = [sample for sample in coldata_samples if sample not in meth_samples]

if missing_from_counts:
    raise SystemExit("Samples in coldata missing from methylation matrices: " + ", ".join(missing_from_counts))

coldata_by_sample = {row["sample"]: row for row in coldata_rows}
all_cytosines = sorted(methylated_matrix)

summary_rows = []
all_result_paths = []
all_significant_paths = []
all_dmr_paths = []

for contrast in contrasts:
    contrast_name = contrast["contrast_name"]
    variable = contrast["variable"]
    numerator = contrast["numerator"]
    denominator = contrast["denominator"]

    if variable not in coldata_fields:
        raise SystemExit(f"Contrast variable not found in coldata: {variable}")

    numerator_samples = [
        row["sample"]
        for row in coldata_rows
        if row.get(variable, "") == numerator
    ]

    denominator_samples = [
        row["sample"]
        for row in coldata_rows
        if row.get(variable, "") == denominator
    ]

    if not numerator_samples:
        raise SystemExit(f"No samples found for numerator group '{numerator}' in contrast '{contrast_name}'")
    if not denominator_samples:
        raise SystemExit(f"No samples found for denominator group '{denominator}' in contrast '{contrast_name}'")

    contrast_dir = OUTDIR / sanitize_name(contrast_name)
    plot_dir = contrast_dir / "plots"
    contrast_dir.mkdir(parents=True, exist_ok=True)
    plot_dir.mkdir(parents=True, exist_ok=True)

    result_rows = []

    for cytosine_id in all_cytosines:
        annotation_row = annotation.get(cytosine_id, {})

        num_m = sum(methylated_matrix[cytosine_id][sample] for sample in numerator_samples)
        num_u = sum(unmethylated_matrix[cytosine_id][sample] for sample in numerator_samples)
        den_m = sum(methylated_matrix[cytosine_id][sample] for sample in denominator_samples)
        den_u = sum(unmethylated_matrix[cytosine_id][sample] for sample in denominator_samples)

        num_cov = num_m + num_u
        den_cov = den_m + den_u

        num_percent = 100.0 * num_m / num_cov if num_cov > 0 else None
        den_percent = 100.0 * den_m / den_cov if den_cov > 0 else None
        delta = None if num_percent is None or den_percent is None else num_percent - den_percent

        tested = num_cov >= MIN_GROUP_COVERAGE and den_cov >= MIN_GROUP_COVERAGE
        pvalue = fisher_exact_two_sided(num_m, num_u, den_m, den_u) if tested else None
        log2_odds_ratio = safe_log2_odds_ratio(num_m, num_u, den_m, den_u) if num_cov > 0 and den_cov > 0 else None

        result_rows.append({
            "contrast_name": contrast_name,
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
            "cytosine_id": cytosine_id,
            "contig": annotation_row.get("contig", ""),
            "start": annotation_row.get("start", ""),
            "end": annotation_row.get("end", ""),
            "context": annotation_row.get("context", ""),
            "numerator_samples": ",".join(numerator_samples),
            "denominator_samples": ",".join(denominator_samples),
            "numerator_methylated_count": int(round(num_m)),
            "numerator_unmethylated_count": int(round(num_u)),
            "numerator_total_coverage": int(round(num_cov)),
            "denominator_methylated_count": int(round(den_m)),
            "denominator_unmethylated_count": int(round(den_u)),
            "denominator_total_coverage": int(round(den_cov)),
            "numerator_percent_methylation": format_number(num_percent),
            "denominator_percent_methylation": format_number(den_percent),
            "delta_percent_methylation": format_number(delta),
            "log2_methylation_odds_ratio": format_number(log2_odds_ratio),
            "pvalue": format_number(pvalue),
            "padj": "",
            "tested": "yes" if tested else "no",
            "significant": "no",
        })

    pvalues = []
    for row in result_rows:
        if row["pvalue"] == "":
            pvalues.append(None)
        else:
            pvalues.append(float(row["pvalue"]))

    padj_values = benjamini_hochberg(pvalues)

    for row, padj in zip(result_rows, padj_values):
        row["padj"] = format_number(padj)

        try:
            delta_value = abs(float(row["delta_percent_methylation"]))
        except Exception:
            delta_value = 0.0

        row["significant"] = (
            "yes"
            if padj is not None
            and padj <= FDR_THRESHOLD
            and delta_value >= MIN_ABS_DELTA_PERCENT
            else "no"
        )

    def sort_key(row):
        padj = float(row["padj"]) if row["padj"] else 1.0
        pvalue = float(row["pvalue"]) if row["pvalue"] else 1.0
        delta_abs = abs(float(row["delta_percent_methylation"])) if row["delta_percent_methylation"] else 0.0
        return (padj, pvalue, -delta_abs, row["cytosine_id"])

    result_rows.sort(key=sort_key)

    result_fields = [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "cytosine_id",
        "contig",
        "start",
        "end",
        "context",
        "numerator_samples",
        "denominator_samples",
        "numerator_methylated_count",
        "numerator_unmethylated_count",
        "numerator_total_coverage",
        "denominator_methylated_count",
        "denominator_unmethylated_count",
        "denominator_total_coverage",
        "numerator_percent_methylation",
        "denominator_percent_methylation",
        "delta_percent_methylation",
        "log2_methylation_odds_ratio",
        "pvalue",
        "padj",
        "tested",
        "significant",
    ]

    results_path = contrast_dir / "differential_methylation_results.tsv"
    significant_path = contrast_dir / "significant_differential_methylation.tsv"
    top_path = contrast_dir / "top_differential_methylation.tsv"
    dmr_path = contrast_dir / "candidate_differentially_methylated_regions.tsv"

    significant_rows = [row for row in result_rows if row["significant"] == "yes"]
    top_rows = result_rows[:100]
    dmr_rows = build_dmr_candidates(result_rows)

    dmr_fields = [
        "region_id",
        "contig",
        "start",
        "end",
        "direction",
        "cytosine_count",
        "mean_delta_percent_methylation",
        "min_pvalue",
        "min_padj",
        "candidate_class",
        "cytosines",
    ]

    write_tsv(results_path, result_rows, result_fields)
    write_tsv(significant_path, significant_rows, result_fields)
    write_tsv(top_path, top_rows, result_fields)
    write_tsv(dmr_path, dmr_rows, dmr_fields)

    all_result_paths.append(str(results_path))
    all_significant_paths.append(str(significant_path))
    all_dmr_paths.append(str(dmr_path))

    volcano_rows = []
    for row in result_rows:
        if row["padj"] == "":
            continue
        padj = max(float(row["padj"]), 1e-300)
        delta = float(row["delta_percent_methylation"]) if row["delta_percent_methylation"] else 0.0
        volcano_rows.append({
            **row,
            "neg_log10_padj": -math.log10(padj),
            "delta_percent_methylation_numeric": delta,
        })

    volcano_plot = plot_dir / "volcano_delta_methylation.svg"
    scatter_plot = plot_dir / "group_methylation_scatter.svg"
    delta_histogram = plot_dir / "delta_methylation_histogram.svg"

    svg_scatter(
        volcano_plot,
        volcano_rows,
        f"Differential methylation: {contrast_name}",
        "delta_percent_methylation_numeric",
        "neg_log10_padj",
        color_key="significant",
        x_label=f"Delta methylation (%): {numerator} - {denominator}",
        y_label="-log10 adjusted p-value",
    )

    svg_scatter(
        scatter_plot,
        result_rows,
        f"Group methylation: {contrast_name}",
        "denominator_percent_methylation",
        "numerator_percent_methylation",
        color_key="significant",
        x_label=f"{denominator} methylation (%)",
        y_label=f"{numerator} methylation (%)",
    )

    delta_values = []
    for row in result_rows:
        if row["delta_percent_methylation"]:
            delta_values.append(float(row["delta_percent_methylation"]))

    svg_histogram(
        delta_histogram,
        delta_values,
        f"Delta methylation distribution: {contrast_name}",
        f"Delta methylation (%): {numerator} - {denominator}",
    )

    hyper_count = sum(
        1 for row in significant_rows
        if row["delta_percent_methylation"] and float(row["delta_percent_methylation"]) > 0
    )
    hypo_count = sum(
        1 for row in significant_rows
        if row["delta_percent_methylation"] and float(row["delta_percent_methylation"]) < 0
    )
    tested_count = sum(1 for row in result_rows if row["tested"] == "yes")

    summary_rows.append({
        "contrast_name": contrast_name,
        "variable": variable,
        "numerator": numerator,
        "denominator": denominator,
        "numerator_sample_count": len(numerator_samples),
        "denominator_sample_count": len(denominator_samples),
        "tested_cytosines": tested_count,
        "significant_cytosines": len(significant_rows),
        "hypermethylated_in_numerator": hyper_count,
        "hypomethylated_in_numerator": hypo_count,
        "candidate_regions": len(dmr_rows),
        "results": str(results_path),
        "significant_results": str(significant_path),
        "candidate_regions_file": str(dmr_path),
        "report": str(contrast_dir / "report.html"),
    })

    report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Differential methylation: {html.escape(contrast_name)}</title>
</head>
<body>
  <h1>Differential methylation: {html.escape(contrast_name)}</h1>
  <p>Contrast: <code>{html.escape(numerator)}</code> vs <code>{html.escape(denominator)}</code> using variable <code>{html.escape(variable)}</code>.</p>

  <h2>Summary</h2>
  <ul>
    <li>Numerator samples: <code>{len(numerator_samples)}</code></li>
    <li>Denominator samples: <code>{len(denominator_samples)}</code></li>
    <li>Tested cytosines: <code>{tested_count}</code></li>
    <li>Significant cytosines: <code>{len(significant_rows)}</code></li>
    <li>Hypermethylated in numerator: <code>{hyper_count}</code></li>
    <li>Hypomethylated in numerator: <code>{hypo_count}</code></li>
    <li>Candidate differentially methylated regions: <code>{len(dmr_rows)}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/volcano_delta_methylation.svg">Volcano plot</a></li>
    <li><a href="plots/group_methylation_scatter.svg">Group methylation scatter plot</a></li>
    <li><a href="plots/delta_methylation_histogram.svg">Delta methylation histogram</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="differential_methylation_results.tsv">All differential methylation results</a></li>
    <li><a href="significant_differential_methylation.tsv">Significant differentially methylated cytosines</a></li>
    <li><a href="top_differential_methylation.tsv">Top differential methylation results</a></li>
    <li><a href="candidate_differentially_methylated_regions.tsv">Candidate differentially methylated regions</a></li>
  </ul>
</body>
</html>
"""
    (contrast_dir / "report.html").write_text(report_html, encoding="utf-8")

summary_fields = [
    "contrast_name",
    "variable",
    "numerator",
    "denominator",
    "numerator_sample_count",
    "denominator_sample_count",
    "tested_cytosines",
    "significant_cytosines",
    "hypermethylated_in_numerator",
    "hypomethylated_in_numerator",
    "candidate_regions",
    "results",
    "significant_results",
    "candidate_regions_file",
    "report",
]

summary_path = OUTDIR / "contrast_summary.tsv"
write_tsv(summary_path, summary_rows, summary_fields)

index_items = []
for row in summary_rows:
    report_path = Path(row["report"]).relative_to(OUTDIR)
    index_items.append(
        f'<li><a href="{html.escape(str(report_path))}">{html.escape(row["contrast_name"])}</a>: '
        f'{row["significant_cytosines"]} significant cytosine(s), '
        f'{row["candidate_regions"]} candidate region(s)</li>'
    )

index_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Differential methylation analysis</title>
</head>
<body>
  <h1>Differential methylation analysis</h1>
  <p>Per-contrast differential methylation testing from validated bisulfite sequencing methylated and unmethylated count matrices.</p>

  <h2>Contrasts</h2>
  <ul>
    {''.join(index_items)}
  </ul>

  <h2>Summary</h2>
  <p><a href="contrast_summary.tsv">contrast_summary.tsv</a></p>
</body>
</html>
"""

index_path = OUTDIR / "report_index.html"
index_path.write_text(index_html, encoding="utf-8")

manifest = {
    "status": "PASS",
    "fdr_threshold": FDR_THRESHOLD,
    "minimum_absolute_delta_percent": MIN_ABS_DELTA_PERCENT,
    "minimum_group_coverage": MIN_GROUP_COVERAGE,
    "contrast_count": len(summary_rows),
    "total_significant_cytosines": sum(int(row["significant_cytosines"]) for row in summary_rows),
    "total_candidate_regions": sum(int(row["candidate_regions"]) for row in summary_rows),
    "inputs": {
        "methylated_counts": str(METHYLATED_COUNTS),
        "unmethylated_counts": str(UNMETHYLATED_COUNTS),
        "percent_methylation": str(PERCENT_MATRIX),
        "cytosine_annotation": str(CYTOSINE_ANNOTATION),
        "coldata": str(COLDATA),
        "contrasts": str(CONTRASTS),
    },
    "outputs": {
        "contrast_summary": str(summary_path),
        "report_index": str(index_path),
        "results": all_result_paths,
        "significant_results": all_significant_paths,
        "candidate_regions": all_dmr_paths,
    },
}

write_json(OUTDIR / "differential_methylation_manifest.json", manifest)

print("Differential methylation analysis complete.")
print(f"Contrasts: {len(summary_rows)}")
print(f"Significant cytosines: {manifest['total_significant_cytosines']}")
print(f"Candidate regions: {manifest['total_candidate_regions']}")
print(f"Outputs written to: {OUTDIR}")