#!/usr/bin/env python3
# language: python

import csv
import json
import math
import re
from pathlib import Path
from html import escape


OUTDIR = Path("ribosome_profiling_plots")
PLOTDIR = OUTDIR / "plots"
TABLEDIR = OUTDIR / "tables"

for directory in [OUTDIR, PLOTDIR, TABLEDIR]:
    directory.mkdir(parents=True, exist_ok=True)

FDR_THRESHOLD = 0.05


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


def is_finite(value):
    return value is not None and math.isfinite(value)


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
    return value if value else "plot"


def svg_begin(width, height):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>',
        'text { font-family: Arial, Helvetica, sans-serif; fill: #222; }',
        '.title { font-size: 22px; font-weight: 700; }',
        '.axis { stroke: #333; stroke-width: 1; }',
        '.grid { stroke: #ddd; stroke-width: 1; }',
        '.label { font-size: 12px; }',
        '.small { font-size: 11px; fill: #555; }',
        '</style>',
    ]


def svg_end():
    return ["</svg>"]


def write_empty_svg(path, title, message):
    width = 900
    height = 280
    lines = svg_begin(width, height)
    lines.append(f'<text class="title" x="40" y="55">{escape(title)}</text>')
    lines.append(f'<text x="40" y="110" font-size="15">{escape(message)}</text>')
    lines.extend(svg_end())
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def write_bar_svg(path, title, data, xlabel="Value", color="#3B75AF", max_items=40):
    clean = []
    for label, value in data:
        value = as_float(value)
        if is_finite(value):
            clean.append((str(label), value))

    clean = clean[:max_items]

    if not clean:
        write_empty_svg(path, title, "No plottable values were available.")
        return

    width = 1100
    left = 250
    right = 80
    top = 85
    bar_h = 22
    gap = 8
    height = max(340, top + len(clean) * (bar_h + gap) + 80)
    plot_w = width - left - right
    max_val = max(value for _, value in clean) or 1.0

    lines = svg_begin(width, height)
    lines.append(f'<text class="title" x="40" y="45">{escape(title)}</text>')
    lines.append(f'<text class="small" x="{left}" y="{height - 25}">{escape(xlabel)}</text>')
    lines.append(f'<line class="axis" x1="{left}" y1="{height - 60}" x2="{width - right}" y2="{height - 60}"/>')

    for i, (label, value) in enumerate(clean):
        y = top + i * (bar_h + gap)
        bar_w = (value / max_val) * plot_w
        lines.append(f'<text class="label" x="35" y="{y + 16}">{escape(label[:36])}</text>')
        lines.append(f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{bar_h}" fill="{color}"/>')
        lines.append(f'<text class="small" x="{left + bar_w + 6:.2f}" y="{y + 15}">{value:.3g}</text>')

    lines.extend(svg_end())
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def write_line_svg(path, title, points, xlabel="X", ylabel="Y", color="#3B75AF"):
    clean = []
    for x, y in points:
        x = as_float(x)
        y = as_float(y)
        if is_finite(x) and is_finite(y):
            clean.append((x, y))

    clean = sorted(clean)

    if len(clean) < 2:
        write_empty_svg(path, title, "Not enough points were available for a line plot.")
        return

    width = 1000
    height = 620
    left = 90
    right = 45
    top = 75
    bottom = 75
    plot_w = width - left - right
    plot_h = height - top - bottom

    xs = [point[0] for point in clean]
    ys = [point[1] for point in clean]

    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)

    if xmin == xmax:
        xmin -= 1
        xmax += 1

    if ymin == ymax:
        ymin -= 1
        ymax += 1

    def sx(x):
        return left + (x - xmin) / (xmax - xmin) * plot_w

    def sy(y):
        return top + plot_h - (y - ymin) / (ymax - ymin) * plot_h

    polyline = " ".join(f"{sx(x):.2f},{sy(y):.2f}" for x, y in clean)

    lines = svg_begin(width, height)
    lines.append(f'<text class="title" x="40" y="45">{escape(title)}</text>')
    lines.append(f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}"/>')
    lines.append(f'<line class="axis" x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}"/>')
    lines.append(f'<text class="small" x="{left + plot_w / 2 - 35}" y="{height - 22}">{escape(xlabel)}</text>')
    lines.append(f'<text class="small" x="18" y="{top + plot_h / 2}" transform="rotate(-90 18,{top + plot_h / 2})">{escape(ylabel)}</text>')
    lines.append(f'<polyline points="{polyline}" fill="none" stroke="{color}" stroke-width="2.5"/>')

    for x, y in clean:
        lines.append(f'<circle cx="{sx(x):.2f}" cy="{sy(y):.2f}" r="3" fill="{color}"/>')

    lines.extend(svg_end())
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def write_scatter_svg(path, title, points, xlabel="X", ylabel="Y"):
    clean = []
    for item in points:
        x = as_float(item.get("x"))
        y = as_float(item.get("y"))
        label = str(item.get("label", ""))
        significant = bool(item.get("significant", False))

        if is_finite(x) and is_finite(y):
            clean.append({
                "x": x,
                "y": y,
                "label": label,
                "significant": significant,
            })

    if not clean:
        write_empty_svg(path, title, "No plottable points were available.")
        return

    width = 1000
    height = 720
    left = 90
    right = 45
    top = 80
    bottom = 85
    plot_w = width - left - right
    plot_h = height - top - bottom

    xs = [point["x"] for point in clean]
    ys = [point["y"] for point in clean]

    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)

    if xmin == xmax:
        xmin -= 1
        xmax += 1

    if ymin == ymax:
        ymin -= 1
        ymax += 1

    xpad = (xmax - xmin) * 0.08
    ypad = (ymax - ymin) * 0.08
    xmin -= xpad
    xmax += xpad
    ymin = min(0, ymin - ypad)
    ymax += ypad

    def sx(x):
        return left + (x - xmin) / (xmax - xmin) * plot_w

    def sy(y):
        return top + plot_h - (y - ymin) / (ymax - ymin) * plot_h

    lines = svg_begin(width, height)
    lines.append(f'<text class="title" x="40" y="45">{escape(title)}</text>')
    lines.append(f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}"/>')
    lines.append(f'<line class="axis" x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}"/>')
    lines.append(f'<text class="small" x="{left + plot_w / 2 - 60}" y="{height - 25}">{escape(xlabel)}</text>')
    lines.append(f'<text class="small" x="18" y="{top + plot_h / 2}" transform="rotate(-90 18,{top + plot_h / 2})">{escape(ylabel)}</text>')

    if xmin < 0 < xmax:
        lines.append(f'<line class="grid" x1="{sx(0):.2f}" y1="{top}" x2="{sx(0):.2f}" y2="{top + plot_h}"/>')

    fdr_y = -math.log10(FDR_THRESHOLD)
    if ymin < fdr_y < ymax:
        lines.append(f'<line class="grid" x1="{left}" y1="{sy(fdr_y):.2f}" x2="{left + plot_w}" y2="{sy(fdr_y):.2f}" stroke-dasharray="5,5"/>')

    for point in clean:
        color = "#C23B22" if point["significant"] else "#555555"
        radius = 4 if point["significant"] else 3
        lines.append(
            f'<circle cx="{sx(point["x"]):.2f}" cy="{sy(point["y"]):.2f}" r="{radius}" fill="{color}">'
            f'<title>{escape(point["label"])}</title></circle>'
        )

    lines.extend(svg_end())
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def color_for_corr(value):
    value = max(-1.0, min(1.0, value))

    if value >= 0:
        t = value
        r = int(255 * (1 - t) + 178 * t)
        g = int(255 * (1 - t) + 24 * t)
        b = int(255 * (1 - t) + 43 * t)
    else:
        t = -value
        r = int(255 * (1 - t) + 33 * t)
        g = int(255 * (1 - t) + 102 * t)
        b = int(255 * (1 - t) + 172 * t)

    return f"#{r:02x}{g:02x}{b:02x}"


def write_heatmap_svg(path, title, labels, matrix):
    if not labels or not matrix:
        write_empty_svg(path, title, "No matrix values were available.")
        return

    n = len(labels)
    cell = max(34, min(80, int(520 / max(1, n))))
    left = 190
    top = 110
    width = left + n * cell + 80
    height = top + n * cell + 120

    lines = svg_begin(width, height)
    lines.append(f'<text class="title" x="40" y="45">{escape(title)}</text>')

    for i, label in enumerate(labels):
        x = left + i * cell + cell / 2
        lines.append(f'<text class="small" x="{x:.1f}" y="{top - 12}" transform="rotate(-45 {x:.1f},{top - 12})">{escape(label[:22])}</text>')
        lines.append(f'<text class="small" x="35" y="{top + i * cell + cell / 2 + 4:.1f}">{escape(label[:24])}</text>')

    for i in range(n):
        for j in range(n):
            value = matrix[i][j]
            color = color_for_corr(value)
            x = left + j * cell
            y = top + i * cell
            lines.append(f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{color}" stroke="white"/>')
            lines.append(f'<text class="small" x="{x + cell / 2 - 11:.1f}" y="{y + cell / 2 + 4:.1f}">{value:.2f}</text>')

    lines.extend(svg_end())
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def pearson(x, y):
    pairs = [(a, b) for a, b in zip(x, y) if is_finite(a) and is_finite(b)]

    if len(pairs) < 2:
        return 0.0

    xs = [a for a, _ in pairs]
    ys = [b for _, b in pairs]

    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)

    numerator = sum((a - mx) * (b - my) for a, b in pairs)
    denx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    deny = math.sqrt(sum((b - my) ** 2 for b in ys))

    if denx == 0 or deny == 0:
        return 0.0

    return numerator / (denx * deny)


def read_count_matrix(path):
    rows = read_tsv(path)
    if not rows:
        return None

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
        return None

    matrix = {}
    annotations = {}

    for row in rows:
        feature_id = row.get(feature_col, "").strip()
        if not feature_id:
            continue

        annotations[feature_id] = {
            key: row.get(key, "")
            for key in row
            if key not in sample_cols
        }

        matrix[feature_id] = {
            sample: as_float(row.get(sample), 0.0)
            for sample in sample_cols
        }

    return {
        "features": list(matrix.keys()),
        "samples": sample_cols,
        "matrix": matrix,
        "annotations": annotations,
    }


def log2(value):
    return math.log(value + 1, 2)


def summarize_count_matrix(count_matrix):
    if count_matrix is None:
        return [], []

    sample_rows = []
    for sample in count_matrix["samples"]:
        values = [count_matrix["matrix"][feature][sample] for feature in count_matrix["features"]]
        sample_rows.append({
            "sample": sample,
            "total_normalized_signal": sum(values),
            "detected_features": sum(1 for value in values if value > 0),
        })

    variance_rows = []
    for feature in count_matrix["features"]:
        values = [
            log2(count_matrix["matrix"][feature][sample])
            for sample in count_matrix["samples"]
        ]

        if len(values) < 2:
            variance = 0.0
        else:
            mean = sum(values) / len(values)
            variance = sum((value - mean) ** 2 for value in values) / (len(values) - 1)

        gene_name = count_matrix["annotations"].get(feature, {}).get("gene_name", "")

        variance_rows.append({
            "feature_id": feature,
            "gene_name": gene_name,
            "log2_variance": variance,
        })

    variance_rows.sort(key=lambda row: as_float(row["log2_variance"], 0.0), reverse=True)
    return sample_rows, variance_rows


def make_correlation_heatmap(count_matrix, path):
    if count_matrix is None or len(count_matrix["samples"]) < 2:
        write_empty_svg(path, "RPF Sample Correlation", "At least two samples are required.")
        return

    samples = count_matrix["samples"]
    vectors = []

    for sample in samples:
        vectors.append([
            log2(count_matrix["matrix"][feature][sample])
            for feature in count_matrix["features"]
        ])

    corr = []
    for i in range(len(samples)):
        row = []
        for j in range(len(samples)):
            row.append(pearson(vectors[i], vectors[j]))
        corr.append(row)

    write_heatmap_svg(path, "RPF Sample Correlation", samples, corr)


def plot_read_length_distribution():
    rows = read_tsv("assign_reads_to_genomic_features/read_length_feature_counts.tsv")
    data = {}

    if rows:
        length_col = choose_col(rows, ["read_length", "length", "aligned_length"])
        count_col = choose_col(rows, ["count", "read_count", "reads", "n_reads"])

        if length_col and count_col:
            for row in rows:
                assay = row.get("assay", "").lower()
                if assay and assay != "riboseq":
                    continue

                length = row.get(length_col, "").strip()
                count = as_float(row.get(count_col), 0.0)
                if length:
                    data[length] = data.get(length, 0.0) + count

    if not data:
        rows = read_tsv("riboseq_qc_and_periodicity/read_length_qc.tsv")
        length_col = choose_col(rows, ["dominant_read_length", "read_length", "length"])
        count_col = choose_col(rows, ["dominant_read_length_count", "read_count", "count", "reads"])

        if length_col and count_col:
            for row in rows:
                length = row.get(length_col, "").strip()
                count = as_float(row.get(count_col), 0.0)
                if length:
                    data[length] = data.get(length, 0.0) + count

    def sort_key(item):
        value = as_float(item[0])
        return value if value is not None else 999999

    plot_data = sorted(data.items(), key=sort_key)

    write_bar_svg(
        PLOTDIR / "read_length_distribution.svg",
        "Ribo-seq Read Length Distribution",
        plot_data,
        xlabel="Read count",
        color="#3B75AF",
    )

    return len(plot_data) > 0


def plot_feature_assignment():
    rows = read_tsv("assign_reads_to_genomic_features/feature_category_counts.tsv")
    data = {}

    if rows:
        feature_col = choose_col(rows, ["feature_category", "feature", "category", "assignment"])
        count_col = choose_col(rows, ["count", "read_count", "reads", "n_reads"])

        if feature_col and count_col:
            for row in rows:
                assay = row.get("assay", "").lower()
                if assay and assay != "riboseq":
                    continue

                feature = row.get(feature_col, "").strip()
                count = as_float(row.get(count_col), 0.0)
                if feature:
                    data[feature] = data.get(feature, 0.0) + count

    if not data:
        rows = read_tsv("riboseq_qc_and_periodicity/feature_assignment_qc.tsv")
        categories = [
            ("CDS", "cds_count"),
            ("UTR", "utr_count"),
            ("exon", "exon_count"),
            ("gene_body", "gene_body_count"),
            ("intergenic", "intergenic_count"),
        ]

        for label, column in categories:
            total = sum(as_float(row.get(column), 0.0) for row in rows)
            if total > 0:
                data[label] = total

    plot_data = sorted(data.items(), key=lambda item: item[1], reverse=True)

    write_bar_svg(
        PLOTDIR / "feature_assignment_summary.svg",
        "Read Assignment to Genomic Features",
        plot_data,
        xlabel="Assigned reads",
        color="#4C956C",
    )

    return len(plot_data) > 0


def plot_periodicity_by_sample():
    rows = read_tsv("riboseq_qc_and_periodicity/periodicity_by_sample.tsv")

    if not rows:
        write_empty_svg(
            PLOTDIR / "periodicity_by_sample.svg",
            "Frame Periodicity by Sample",
            "No periodicity table was found."
        )
        return False

    sample_col = choose_col(rows, ["sample", "sample_id", "name"])
    metric_col = choose_col(rows, [
        "frame0_fraction",
        "p_site_frame_0_fraction",
        "periodicity_score",
        "in_frame_fraction",
        "major_frame_fraction",
    ])

    if sample_col is None or metric_col is None:
        write_empty_svg(
            PLOTDIR / "periodicity_by_sample.svg",
            "Frame Periodicity by Sample",
            "No recognizable sample or periodicity columns were found."
        )
        return False

    data = []
    for row in rows:
        sample = row.get(sample_col, "")
        value = as_float(row.get(metric_col))
        if sample and value is not None:
            data.append((sample, value))

    write_bar_svg(
        PLOTDIR / "periodicity_by_sample.svg",
        "Frame Periodicity by Sample",
        data,
        xlabel=metric_col,
        color="#7B5EA7",
    )

    return len(data) > 0


def plot_periodicity_by_read_length():
    rows = read_tsv("riboseq_qc_and_periodicity/periodicity_by_read_length.tsv")

    if not rows:
        write_empty_svg(
            PLOTDIR / "periodicity_by_read_length.svg",
            "Frame Periodicity by Read Length",
            "No periodicity-by-length table was found."
        )
        return False

    length_col = choose_col(rows, ["read_length", "length", "aligned_length"])
    metric_col = choose_col(rows, [
        "frame0_fraction",
        "p_site_frame_0_fraction",
        "periodicity_score",
        "in_frame_fraction",
        "major_frame_fraction",
    ])

    if length_col is None or metric_col is None:
        write_empty_svg(
            PLOTDIR / "periodicity_by_read_length.svg",
            "Frame Periodicity by Read Length",
            "No recognizable read-length or periodicity columns were found."
        )
        return False

    aggregated = {}
    counts = {}

    for row in rows:
        length = row.get(length_col, "")
        value = as_float(row.get(metric_col))

        if length and value is not None:
            aggregated[length] = aggregated.get(length, 0.0) + value
            counts[length] = counts.get(length, 0) + 1

    data = [(length, aggregated[length] / counts[length]) for length in aggregated]

    def sort_key(item):
        value = as_float(item[0])
        return value if value is not None else 999999

    data = sorted(data, key=sort_key)

    write_bar_svg(
        PLOTDIR / "periodicity_by_read_length.svg",
        "Frame Periodicity by Read Length",
        data,
        xlabel=metric_col,
        color="#8F5D46",
    )

    return len(data) > 0


def plot_start_codon_profile():
    rows = read_tsv("infer_p_site_offsets/start_codon_metagene_profile.tsv")

    if not rows:
        rows = read_tsv("riboseq_qc_and_periodicity/start_codon_profile_summary.tsv")

    if not rows:
        write_empty_svg(
            PLOTDIR / "start_codon_metagene_profile.svg",
            "Start-Codon Metagene Profile",
            "No start-codon profile table was found."
        )
        return False

    position_col = choose_col(rows, ["distance_to_start_codon", "position", "relative_position", "offset"])
    count_col = choose_col(rows, ["count", "read_count", "signal", "mean_signal", "p_site_count"])

    if position_col is None or count_col is None:
        write_empty_svg(
            PLOTDIR / "start_codon_metagene_profile.svg",
            "Start-Codon Metagene Profile",
            "No recognizable position or signal columns were found."
        )
        return False

    data = {}
    for row in rows:
        pos = as_float(row.get(position_col))
        count = as_float(row.get(count_col))

        if pos is not None and count is not None:
            data[pos] = data.get(pos, 0.0) + count

    points = sorted(data.items())

    write_line_svg(
        PLOTDIR / "start_codon_metagene_profile.svg",
        "Start-Codon Metagene Profile",
        points,
        xlabel="Position relative to start codon",
        ylabel="P-site count",
        color="#2F6F73",
    )

    return len(points) > 1


def plot_p_site_offsets():
    rows = read_tsv("riboseq_qc_and_periodicity/p_site_offset_qc.tsv")

    if not rows:
        rows = read_tsv("infer_p_site_offsets/p_site_offsets.tsv")

    if not rows:
        write_empty_svg(
            PLOTDIR / "p_site_offsets.svg",
            "P-site Offsets",
            "No P-site offset table was found."
        )
        return False

    length_col = choose_col(rows, ["read_length", "length", "aligned_length"])
    offset_col = choose_col(rows, ["p_site_offset", "offset", "selected_offset"])

    if length_col is None or offset_col is None:
        write_empty_svg(
            PLOTDIR / "p_site_offsets.svg",
            "P-site Offsets",
            "No recognizable read-length or offset columns were found."
        )
        return False

    data = {}
    for row in rows:
        length = as_float(row.get(length_col))
        offset = as_float(row.get(offset_col))

        if length is not None and offset is not None:
            data[length] = offset

    points = sorted(data.items())

    write_line_svg(
        PLOTDIR / "p_site_offsets.svg",
        "P-site Offset by Read Length",
        points,
        xlabel="Read length",
        ylabel="P-site offset",
        color="#C66B3D",
    )

    return len(points) > 1


def plot_normalized_counts():
    norm_path = Path("normalize_rpf_counts/riboseq/riboseq_normalized_counts.tsv")
    fallback_path = Path("build_rpf_count_matrix/riboseq_rpf_counts.tsv")

    path = norm_path if norm_path.exists() else fallback_path
    matrix = read_count_matrix(path)

    sample_summary, variance_rows = summarize_count_matrix(matrix)

    write_tsv(
        sample_summary,
        TABLEDIR / "rpf_sample_count_summary.tsv",
        ["sample", "total_normalized_signal", "detected_features"],
    )

    write_tsv(
        variance_rows[:50],
        TABLEDIR / "top_variable_rpf_features.tsv",
        ["feature_id", "gene_name", "log2_variance"],
    )

    if matrix is None:
        write_empty_svg(
            PLOTDIR / "rpf_sample_correlation.svg",
            "RPF Sample Correlation",
            "No usable RPF count matrix was found."
        )
        write_empty_svg(
            PLOTDIR / "top_variable_rpf_features.svg",
            "Top Variable RPF Features",
            "No usable RPF count matrix was found."
        )
        return False

    make_correlation_heatmap(matrix, PLOTDIR / "rpf_sample_correlation.svg")

    top = []
    for row in variance_rows[:20]:
        label = row["gene_name"] or row["feature_id"]
        top.append((label, row["log2_variance"]))

    write_bar_svg(
        PLOTDIR / "top_variable_rpf_features.svg",
        "Top Variable RPF Features",
        top,
        xlabel="Variance of log2 normalized RPF counts",
        color="#526D82",
        max_items=20,
    )

    return True


def parse_result_rows(path, mode):
    rows = read_tsv(path)
    if not rows:
        return []

    feature_col = choose_col(rows, ["gene_id", "feature_id", "id"])
    if feature_col is None:
        feature_col = list(rows[0].keys())[0]

    if mode == "te":
        lfc_col = choose_col(rows, ["delta_log2_te", "deseq2_log2FoldChange", "log2FoldChange"])
        padj_col = choose_col(rows, ["deseq2_padj", "te_padj", "padj", "adjusted_pvalue", "fdr"])
    else:
        lfc_col = choose_col(rows, ["log2FoldChange", "deseq2_log2FoldChange", "log2_fold_change"])
        padj_col = choose_col(rows, ["padj", "deseq2_padj", "adjusted_pvalue", "fdr"])

    if lfc_col is None or padj_col is None:
        return []

    points = []
    for row in rows:
        lfc = as_float(row.get(lfc_col))
        padj = as_float(row.get(padj_col))

        if lfc is None or padj is None or padj <= 0:
            continue

        points.append({
            "x": lfc,
            "y": -math.log10(padj),
            "label": row.get(feature_col, ""),
            "significant": padj < FDR_THRESHOLD and abs(lfc) >= 1,
        })

    return points


def current_differential_occupancy_result_files():
    summary_rows = read_tsv("differential_ribosome_occupancy/contrast_summary.tsv")
    files = []

    if summary_rows:
        for row in summary_rows:
            contrast = str(row.get("contrast_name", "")).strip()
            result_path = Path(str(row.get("results", "")).strip())

            if not result_path.exists() and contrast:
                result_path = (
                    Path("differential_ribosome_occupancy")
                    / sanitize_name(contrast)
                    / "deseq2_ribosome_occupancy_results.tsv"
                )

            if contrast and result_path.exists():
                files.append((contrast, result_path))

    if not files:
        for path in sorted(Path("differential_ribosome_occupancy").glob("*/deseq2_ribosome_occupancy_results.tsv")):
            files.append((path.parent.name, path))

    return files


def plot_differential_occupancy():
    result_files = current_differential_occupancy_result_files()
    generated = []

    for contrast, result_file in result_files:
        points = parse_result_rows(result_file, mode="occupancy")
        plot_path = PLOTDIR / f"differential_ribosome_occupancy_{sanitize_name(contrast)}_volcano.svg"

        write_scatter_svg(
            plot_path,
            f"Differential Ribosome Occupancy: {contrast}",
            points,
            xlabel="log2 fold change",
            ylabel="-log10 adjusted p-value",
        )

        generated.append({
            "contrast": contrast,
            "source": str(result_file),
            "plot": str(plot_path),
            "points": len(points),
        })

    write_tsv(
        generated,
        TABLEDIR / "differential_occupancy_plot_manifest.tsv",
        ["contrast", "source", "plot", "points"],
    )

    return generated


def plot_translation_efficiency():
    result_files = sorted(
        Path("translation_efficiency_analysis/contrasts").glob("*/translation_efficiency_results.tsv")
    )

    generated = []

    for result_file in result_files:
        contrast = result_file.parent.name
        points = parse_result_rows(result_file, mode="te")
        plot_path = PLOTDIR / f"translation_efficiency_{sanitize_name(contrast)}_volcano.svg"

        write_scatter_svg(
            plot_path,
            f"Translation Efficiency: {contrast}",
            points,
            xlabel="Delta log2 translation efficiency",
            ylabel="-log10 adjusted p-value",
        )

        generated.append({
            "contrast": contrast,
            "source": str(result_file),
            "plot": str(plot_path),
            "points": len(points),
        })

    write_tsv(
        generated,
        TABLEDIR / "translation_efficiency_plot_manifest.tsv",
        ["contrast", "source", "plot", "points"],
    )

    return generated


plot_status = []

for name, func in [
    ("read_length_distribution", plot_read_length_distribution),
    ("feature_assignment_summary", plot_feature_assignment),
    ("periodicity_by_sample", plot_periodicity_by_sample),
    ("periodicity_by_read_length", plot_periodicity_by_read_length),
    ("start_codon_metagene_profile", plot_start_codon_profile),
    ("p_site_offsets", plot_p_site_offsets),
    ("normalized_rpf_counts", plot_normalized_counts),
]:
    try:
        ok = func()
        plot_status.append({
            "plot_group": name,
            "status": "ok" if ok else "empty",
            "plot_count": "",
            "message": "",
        })
    except Exception as exc:
        plot_status.append({
            "plot_group": name,
            "status": "error",
            "plot_count": "",
            "message": str(exc),
        })
        write_empty_svg(PLOTDIR / f"{name}.svg", name.replace("_", " ").title(), str(exc))

try:
    occupancy_plots = plot_differential_occupancy()
    plot_status.append({
        "plot_group": "differential_ribosome_occupancy",
        "status": "ok" if occupancy_plots else "empty",
        "plot_count": len(occupancy_plots),
        "message": "",
    })
except Exception as exc:
    occupancy_plots = []
    plot_status.append({
        "plot_group": "differential_ribosome_occupancy",
        "status": "error",
        "plot_count": "",
        "message": str(exc),
    })

try:
    te_plots = plot_translation_efficiency()
    plot_status.append({
        "plot_group": "translation_efficiency",
        "status": "ok" if te_plots else "empty",
        "plot_count": len(te_plots),
        "message": "",
    })
except Exception as exc:
    te_plots = []
    plot_status.append({
        "plot_group": "translation_efficiency",
        "status": "error",
        "plot_count": "",
        "message": str(exc),
    })

write_tsv(
    plot_status,
    OUTDIR / "plot_status.tsv",
    ["plot_group", "status", "plot_count", "message"],
)

manifest = []

for path in sorted(PLOTDIR.glob("*.svg")):
    manifest.append({
        "type": "plot",
        "path": str(path),
        "exists": path.exists(),
        "size_bytes": path.stat().st_size if path.exists() else None,
    })

for path in sorted(TABLEDIR.glob("*.tsv")):
    manifest.append({
        "type": "table",
        "path": str(path),
        "exists": path.exists(),
        "size_bytes": path.stat().st_size if path.exists() else None,
    })

manifest.append({
    "type": "table",
    "path": str(OUTDIR / "plot_status.tsv"),
    "exists": (OUTDIR / "plot_status.tsv").exists(),
    "size_bytes": (OUTDIR / "plot_status.tsv").stat().st_size if (OUTDIR / "plot_status.tsv").exists() else None,
})

with (OUTDIR / "plot_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

plot_items = []
for path in sorted(PLOTDIR.glob("*.svg")):
    rel = path.relative_to(OUTDIR)
    title = path.stem.replace("_", " ").title()
    plot_items.append(
        f'<section><h2>{escape(title)}</h2>'
        f'<p><a href="{escape(str(rel))}">{escape(str(rel))}</a></p>'
        f'<img src="{escape(str(rel))}" style="max-width:100%; border:1px solid #ddd;">'
        f'</section>'
    )

table_items = []
for path in sorted(TABLEDIR.glob("*.tsv")):
    rel = path.relative_to(OUTDIR)
    table_items.append(f'<li><a href="{escape(str(rel))}">{escape(str(rel))}</a></li>')

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Ribosome Profiling Plots</title>
  <style>
    body {{ font-family: Arial, Helvetica, sans-serif; margin: 32px; color: #222; }}
    h1 {{ margin-bottom: 0.25rem; }}
    section {{ margin: 28px 0 42px 0; }}
    code {{ background: #f5f5f5; padding: 2px 4px; }}
    img {{ background: white; }}
  </style>
</head>
<body>
  <h1>Ribosome Profiling Plots</h1>
  <p>This report collects QC, periodicity, normalized-count, differential ribosome occupancy, and optional translation-efficiency plots.</p>

  <h2>Summary</h2>
  <ul>
    <li><a href="plot_status.tsv">Plot status table</a></li>
    <li><a href="plot_manifest.json">Output manifest</a></li>
    {''.join(table_items)}
  </ul>

  {''.join(plot_items)}
</body>
</html>
"""

(OUTDIR / "report_index.html").write_text(html, encoding="utf-8")

print(f"Ribosome profiling plot report written to: {OUTDIR / 'report_index.html'}")
print(f"Generated plots: {len(list(PLOTDIR.glob('*.svg')))}")
print(f"Generated tables: {len(list(TABLEDIR.glob('*.tsv')))}")