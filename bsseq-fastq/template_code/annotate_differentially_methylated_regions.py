#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


DM_DIR = Path("differential_methylation_analysis")
REF_DIR = Path("check_reference_genome")
OUTDIR = Path("annotate_differentially_methylated_regions")

CONTRAST_SUMMARY = DM_DIR / "contrast_summary.tsv"
GENE_ANNOTATION = REF_DIR / "gene_annotation.tsv"

PROMOTER_UPSTREAM = 1000
PROMOTER_DOWNSTREAM = 200
NEARBY_DISTANCE = 5000

OUTDIR.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")
        rows = [dict(row) for row in reader if any((value or "").strip() for value in row.values())]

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


def sanitize_name(value):
    value = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in str(value))
    value = value.strip("_")
    return value or "contrast"


def parse_int(value, default=None):
    try:
        return int(float(value))
    except Exception:
        return default


def parse_float(value, default=None):
    try:
        parsed = float(value)
    except Exception:
        return default

    if math.isnan(parsed) or math.isinf(parsed):
        return default

    return parsed


def intervals_overlap(start_a, end_a, start_b, end_b):
    return start_a <= end_b and start_b <= end_a


def interval_distance(start_a, end_a, start_b, end_b):
    if intervals_overlap(start_a, end_a, start_b, end_b):
        return 0
    if end_a < start_b:
        return start_b - end_a
    return start_a - end_b


def promoter_interval(gene):
    if gene["strand"] == "-":
        start = max(1, gene["end"] - PROMOTER_DOWNSTREAM)
        end = gene["end"] + PROMOTER_UPSTREAM
    else:
        start = max(1, gene["start"] - PROMOTER_UPSTREAM)
        end = gene["start"] + PROMOTER_DOWNSTREAM

    return start, end


def classify_relation(start, end, gene):
    promoter_start, promoter_end = promoter_interval(gene)

    if intervals_overlap(start, end, promoter_start, promoter_end):
        return "promoter"

    if intervals_overlap(start, end, gene["start"], gene["end"]):
        return "gene_body"

    distance = interval_distance(start, end, gene["start"], gene["end"])

    if distance <= NEARBY_DISTANCE:
        if gene["strand"] == "-":
            if end < gene["start"]:
                return "downstream"
            return "upstream"
        else:
            if end < gene["start"]:
                return "upstream"
            return "downstream"

    return "nearest_intergenic"


def load_genes():
    fieldnames, rows = read_tsv(GENE_ANNOTATION)
    required = {"gene_id", "contig", "start", "end"}
    missing = required - set(fieldnames)

    if missing:
        raise SystemExit("gene_annotation.tsv missing columns: " + ", ".join(sorted(missing)))

    genes = []
    for row in rows:
        start = parse_int(row.get("start"))
        end = parse_int(row.get("end"))

        if start is None or end is None:
            continue

        if end < start:
            start, end = end, start

        genes.append({
            "gene_id": (row.get("gene_id") or "").strip(),
            "gene_name": (row.get("gene_name") or "").strip(),
            "contig": (row.get("contig") or "").strip(),
            "start": start,
            "end": end,
            "strand": (row.get("strand") or ".").strip() or ".",
            "length": parse_int(row.get("length"), end - start + 1),
            "transcript_count": parse_int(row.get("transcript_count"), 0),
            "exon_count": parse_int(row.get("exon_count"), 0),
        })

    if not genes:
        raise SystemExit("No usable genes found in check_reference_genome/gene_annotation.tsv")

    by_contig = {}
    for gene in genes:
        by_contig.setdefault(gene["contig"], []).append(gene)

    for contig in by_contig:
        by_contig[contig].sort(key=lambda gene: (gene["start"], gene["end"], gene["gene_id"]))

    return genes, by_contig


def annotate_interval(contig, start, end, genes_by_contig):
    candidates = genes_by_contig.get(contig, [])

    if not candidates:
        return {
            "annotation_class": "unannotated_contig",
            "gene_id": "",
            "gene_name": "",
            "gene_contig": "",
            "gene_start": "",
            "gene_end": "",
            "gene_strand": "",
            "distance_to_gene": "",
            "overlapping_gene_ids": "",
            "overlapping_gene_names": "",
        }

    overlapping = [
        gene for gene in candidates
        if intervals_overlap(start, end, gene["start"], gene["end"])
        or intervals_overlap(start, end, promoter_interval(gene)[0], promoter_interval(gene)[1])
    ]

    if overlapping:
        priority = {"promoter": 0, "gene_body": 1, "upstream": 2, "downstream": 3, "nearest_intergenic": 4}
        overlapping.sort(
            key=lambda gene: (
                priority.get(classify_relation(start, end, gene), 99),
                interval_distance(start, end, gene["start"], gene["end"]),
                gene["gene_id"],
            )
        )
        gene = overlapping[0]
        relation = classify_relation(start, end, gene)
        distance = interval_distance(start, end, gene["start"], gene["end"])

        return {
            "annotation_class": relation,
            "gene_id": gene["gene_id"],
            "gene_name": gene["gene_name"],
            "gene_contig": gene["contig"],
            "gene_start": gene["start"],
            "gene_end": gene["end"],
            "gene_strand": gene["strand"],
            "distance_to_gene": distance,
            "overlapping_gene_ids": ",".join(sorted({g["gene_id"] for g in overlapping if g["gene_id"]})),
            "overlapping_gene_names": ",".join(sorted({g["gene_name"] for g in overlapping if g["gene_name"]})),
        }

    nearest = min(
        candidates,
        key=lambda gene: (interval_distance(start, end, gene["start"], gene["end"]), gene["gene_id"])
    )
    distance = interval_distance(start, end, nearest["start"], nearest["end"])

    relation = classify_relation(start, end, nearest)
    if distance > NEARBY_DISTANCE:
        relation = "intergenic"

    return {
        "annotation_class": relation,
        "gene_id": nearest["gene_id"],
        "gene_name": nearest["gene_name"],
        "gene_contig": nearest["contig"],
        "gene_start": nearest["start"],
        "gene_end": nearest["end"],
        "gene_strand": nearest["strand"],
        "distance_to_gene": distance,
        "overlapping_gene_ids": "",
        "overlapping_gene_names": "",
    }


def svg_barplot(path, rows, title, label_key, value_key, x_label):
    width = 950
    height = 620
    margin_left = 210
    margin_right = 40
    margin_top = 70
    margin_bottom = 70

    clean = []
    for row in rows:
        value = parse_float(row.get(value_key), 0.0)
        label = str(row.get(label_key, ""))
        if label:
            clean.append((label, value))

    clean = clean[:20]

    if not clean:
        path.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
            f'<text x="30" y="40">{html.escape(title)}: no values</text></svg>',
            encoding="utf-8"
        )
        return

    max_value = max(value for _, value in clean)
    if max_value <= 0:
        max_value = 1

    plot_width = width - margin_left - margin_right
    row_height = min(28, (height - margin_top - margin_bottom) / max(1, len(clean)))

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="34" text-anchor="middle" font-size="22" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{margin_left + plot_width / 2}" y="{height - 24}" text-anchor="middle" font-size="14" font-family="Arial">{html.escape(x_label)}</text>',
    ]

    for i, (label, value) in enumerate(clean):
        y = margin_top + i * row_height
        bar_width = value / max_value * plot_width

        elements.append(f'<text x="{margin_left - 12}" y="{y + row_height * 0.65:.1f}" text-anchor="end" font-size="12" font-family="Arial">{html.escape(label)}</text>')
        elements.append(f'<rect x="{margin_left}" y="{y + 4:.1f}" width="{bar_width:.1f}" height="{max(2, row_height - 8):.1f}" fill="#4c78a8" opacity="0.85"/>')
        elements.append(f'<text x="{margin_left + bar_width + 6:.1f}" y="{y + row_height * 0.65:.1f}" font-size="12" font-family="Arial">{value:g}</text>')

    elements.append("</svg>")
    path.write_text("\n".join(elements), encoding="utf-8")


def annotate_rows(rows, genes_by_contig):
    annotated = []

    for row in rows:
        contig = (row.get("contig") or "").strip()
        start = parse_int(row.get("start"))
        end = parse_int(row.get("end"))

        if start is None or end is None:
            annotation = {
                "annotation_class": "missing_coordinates",
                "gene_id": "",
                "gene_name": "",
                "gene_contig": "",
                "gene_start": "",
                "gene_end": "",
                "gene_strand": "",
                "distance_to_gene": "",
                "overlapping_gene_ids": "",
                "overlapping_gene_names": "",
            }
        else:
            if end < start:
                start, end = end, start
            annotation = annotate_interval(contig, start, end, genes_by_contig)

        annotated.append({**row, **annotation})

    return annotated


def summarize_by_gene(annotated_rows):
    by_gene = {}

    for row in annotated_rows:
        gene_id = row.get("gene_id", "")
        if not gene_id:
            continue

        key = (row.get("contrast_name", ""), gene_id)
        delta = parse_float(row.get("delta_percent_methylation"), 0.0)
        padj = parse_float(row.get("padj"), None)
        significant = row.get("significant") == "yes"

        if key not in by_gene:
            by_gene[key] = {
                "contrast_name": row.get("contrast_name", ""),
                "gene_id": gene_id,
                "gene_name": row.get("gene_name", ""),
                "annotation_classes": set(),
                "cytosine_count": 0,
                "significant_cytosines": 0,
                "hypermethylated_cytosines": 0,
                "hypomethylated_cytosines": 0,
                "delta_sum": 0.0,
                "max_abs_delta_percent_methylation": 0.0,
                "best_padj": None,
            }

        item = by_gene[key]
        item["cytosine_count"] += 1
        item["annotation_classes"].add(row.get("annotation_class", ""))

        if significant:
            item["significant_cytosines"] += 1
            if delta > 0:
                item["hypermethylated_cytosines"] += 1
            elif delta < 0:
                item["hypomethylated_cytosines"] += 1

        item["delta_sum"] += delta
        item["max_abs_delta_percent_methylation"] = max(
            item["max_abs_delta_percent_methylation"],
            abs(delta)
        )

        if padj is not None:
            if item["best_padj"] is None or padj < item["best_padj"]:
                item["best_padj"] = padj

    summary = []
    for item in by_gene.values():
        mean_delta = item["delta_sum"] / item["cytosine_count"] if item["cytosine_count"] else 0.0
        direction = "mixed"
        if item["hypermethylated_cytosines"] > 0 and item["hypomethylated_cytosines"] == 0:
            direction = "hypermethylated"
        elif item["hypomethylated_cytosines"] > 0 and item["hypermethylated_cytosines"] == 0:
            direction = "hypomethylated"
        elif item["significant_cytosines"] == 0:
            direction = "not_significant"

        summary.append({
            "contrast_name": item["contrast_name"],
            "gene_id": item["gene_id"],
            "gene_name": item["gene_name"],
            "annotation_classes": ",".join(sorted(x for x in item["annotation_classes"] if x)),
            "cytosine_count": item["cytosine_count"],
            "significant_cytosines": item["significant_cytosines"],
            "hypermethylated_cytosines": item["hypermethylated_cytosines"],
            "hypomethylated_cytosines": item["hypomethylated_cytosines"],
            "mean_delta_percent_methylation": f"{mean_delta:.6g}",
            "max_abs_delta_percent_methylation": f'{item["max_abs_delta_percent_methylation"]:.6g}',
            "best_padj": "" if item["best_padj"] is None else f'{item["best_padj"]:.6g}',
            "gene_level_direction": direction,
        })

    summary.sort(
        key=lambda row: (
            row["contrast_name"],
            -int(row["significant_cytosines"]),
            parse_float(row["best_padj"], 1.0),
            row["gene_id"],
        )
    )

    return summary


def load_contrast_summary():
    fieldnames, rows = read_tsv(CONTRAST_SUMMARY)
    required = {"contrast_name", "results", "significant_results", "candidate_regions_file"}
    missing = required - set(fieldnames)

    if missing:
        raise SystemExit("differential_methylation_analysis/contrast_summary.tsv missing columns: " + ", ".join(sorted(missing)))

    return rows


genes, genes_by_contig = load_genes()
contrast_summary = load_contrast_summary()

all_contrast_outputs = []
all_gene_summaries = []

annotation_fields = [
    "annotation_class",
    "gene_id",
    "gene_name",
    "gene_contig",
    "gene_start",
    "gene_end",
    "gene_strand",
    "distance_to_gene",
    "overlapping_gene_ids",
    "overlapping_gene_names",
]

contrast_report_rows = []

for contrast in contrast_summary:
    contrast_name = contrast["contrast_name"]
    contrast_dir = OUTDIR / sanitize_name(contrast_name)
    plots_dir = contrast_dir / "plots"
    contrast_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)

    results_path = Path(contrast["results"])
    significant_path = Path(contrast["significant_results"])
    regions_path = Path(contrast["candidate_regions_file"])

    result_fields, result_rows = read_tsv(results_path)
    significant_fields, significant_rows = read_tsv(significant_path)

    if regions_path.exists():
        region_fields, region_rows = read_tsv(regions_path)
    else:
        region_fields = []
        region_rows = []

    annotated_results = annotate_rows(result_rows, genes_by_contig)
    annotated_significant = annotate_rows(significant_rows, genes_by_contig)
    annotated_regions = annotate_rows(region_rows, genes_by_contig)

    result_out = contrast_dir / "annotated_differential_methylation_results.tsv"
    significant_out = contrast_dir / "annotated_significant_differential_methylation.tsv"
    regions_out = contrast_dir / "annotated_candidate_differentially_methylated_regions.tsv"

    result_out_fields = result_fields + [field for field in annotation_fields if field not in result_fields]
    significant_out_fields = significant_fields + [field for field in annotation_fields if field not in significant_fields]
    region_out_fields = region_fields + [field for field in annotation_fields if field not in region_fields]

    write_tsv(result_out, annotated_results, result_out_fields)
    write_tsv(significant_out, annotated_significant, significant_out_fields)

    if region_out_fields:
        write_tsv(regions_out, annotated_regions, region_out_fields)
    else:
        write_tsv(regions_out, [], [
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
        ] + annotation_fields)

    gene_summary = summarize_by_gene(annotated_results)
    gene_summary_out = contrast_dir / "gene_level_differential_methylation_summary.tsv"

    gene_summary_fields = [
        "contrast_name",
        "gene_id",
        "gene_name",
        "annotation_classes",
        "cytosine_count",
        "significant_cytosines",
        "hypermethylated_cytosines",
        "hypomethylated_cytosines",
        "mean_delta_percent_methylation",
        "max_abs_delta_percent_methylation",
        "best_padj",
        "gene_level_direction",
    ]

    write_tsv(gene_summary_out, gene_summary, gene_summary_fields)
    all_gene_summaries.extend(gene_summary)

    class_counts = {}
    for row in annotated_significant:
        klass = row.get("annotation_class", "unclassified") or "unclassified"
        class_counts[klass] = class_counts.get(klass, 0) + 1

    class_summary = [
        {"annotation_class": key, "significant_cytosines": value}
        for key, value in sorted(class_counts.items(), key=lambda item: (-item[1], item[0]))
    ]

    class_summary_out = contrast_dir / "annotation_class_summary.tsv"
    write_tsv(class_summary_out, class_summary, ["annotation_class", "significant_cytosines"])

    top_genes = [
        row for row in gene_summary
        if int(row["significant_cytosines"]) > 0
    ]
    top_genes.sort(key=lambda row: (-int(row["significant_cytosines"]), parse_float(row["best_padj"], 1.0)))

    svg_barplot(
        plots_dir / "top_genes_by_significant_cytosines.svg",
        top_genes,
        f"Top annotated genes: {contrast_name}",
        "gene_id",
        "significant_cytosines",
        "Significant cytosines",
    )

    svg_barplot(
        plots_dir / "annotation_class_counts.svg",
        class_summary,
        f"Annotation classes: {contrast_name}",
        "annotation_class",
        "significant_cytosines",
        "Significant cytosines",
    )

    significant_gene_count = len({row["gene_id"] for row in top_genes if row.get("gene_id")})
    promoter_count = class_counts.get("promoter", 0)
    gene_body_count = class_counts.get("gene_body", 0)

    report_path = contrast_dir / "report.html"

    report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Annotated differential methylation: {html.escape(contrast_name)}</title>
</head>
<body>
  <h1>Annotated differential methylation: {html.escape(contrast_name)}</h1>

  <h2>Summary</h2>
  <ul>
    <li>Annotated differential methylation rows: <code>{len(annotated_results)}</code></li>
    <li>Significant differentially methylated cytosines: <code>{len(annotated_significant)}</code></li>
    <li>Genes with significant methylation changes: <code>{significant_gene_count}</code></li>
    <li>Candidate methylated regions: <code>{len(annotated_regions)}</code></li>
    <li>Promoter significant cytosines: <code>{promoter_count}</code></li>
    <li>Gene body significant cytosines: <code>{gene_body_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/top_genes_by_significant_cytosines.svg">Top genes by significant cytosines</a></li>
    <li><a href="plots/annotation_class_counts.svg">Annotation class counts</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="annotated_differential_methylation_results.tsv">Annotated differential methylation results</a></li>
    <li><a href="annotated_significant_differential_methylation.tsv">Annotated significant cytosines</a></li>
    <li><a href="annotated_candidate_differentially_methylated_regions.tsv">Annotated candidate regions</a></li>
    <li><a href="gene_level_differential_methylation_summary.tsv">Gene-level methylation summary</a></li>
    <li><a href="annotation_class_summary.tsv">Annotation class summary</a></li>
  </ul>
</body>
</html>
"""

    report_path.write_text(report_html, encoding="utf-8")

    row = {
        "contrast_name": contrast_name,
        "annotated_results": str(result_out),
        "annotated_significant_results": str(significant_out),
        "annotated_candidate_regions": str(regions_out),
        "gene_level_summary": str(gene_summary_out),
        "annotation_class_summary": str(class_summary_out),
        "report": str(report_path),
        "significant_cytosines": len(annotated_significant),
        "significant_genes": significant_gene_count,
        "candidate_regions": len(annotated_regions),
        "promoter_significant_cytosines": promoter_count,
        "gene_body_significant_cytosines": gene_body_count,
    }

    contrast_report_rows.append(row)
    all_contrast_outputs.append(row)

summary_out = OUTDIR / "annotation_summary.tsv"
summary_fields = [
    "contrast_name",
    "significant_cytosines",
    "significant_genes",
    "candidate_regions",
    "promoter_significant_cytosines",
    "gene_body_significant_cytosines",
    "annotated_results",
    "annotated_significant_results",
    "annotated_candidate_regions",
    "gene_level_summary",
    "annotation_class_summary",
    "report",
]
write_tsv(summary_out, contrast_report_rows, summary_fields)

combined_gene_out = OUTDIR / "combined_gene_level_differential_methylation_summary.tsv"
combined_gene_fields = [
    "contrast_name",
    "gene_id",
    "gene_name",
    "annotation_classes",
    "cytosine_count",
    "significant_cytosines",
    "hypermethylated_cytosines",
    "hypomethylated_cytosines",
    "mean_delta_percent_methylation",
    "max_abs_delta_percent_methylation",
    "best_padj",
    "gene_level_direction",
]
write_tsv(combined_gene_out, all_gene_summaries, combined_gene_fields)

index_items = []
for row in contrast_report_rows:
    report_rel = Path(row["report"]).relative_to(OUTDIR)
    index_items.append(
        f'<li><a href="{html.escape(str(report_rel))}">{html.escape(row["contrast_name"])}</a>: '
        f'{row["significant_cytosines"]} significant cytosine(s), '
        f'{row["significant_genes"]} gene(s), '
        f'{row["candidate_regions"]} candidate region(s)</li>'
    )

index_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Differential methylation annotation</title>
</head>
<body>
  <h1>Differential methylation annotation</h1>
  <p>Annotated differentially methylated cytosines and candidate methylated regions using the checked gene annotation.</p>

  <h2>Contrasts</h2>
  <ul>
    {''.join(index_items)}
  </ul>

  <h2>Combined Outputs</h2>
  <ul>
    <li><a href="annotation_summary.tsv">Annotation summary</a></li>
    <li><a href="combined_gene_level_differential_methylation_summary.tsv">Combined gene-level methylation summary</a></li>
  </ul>
</body>
</html>
"""

index_path = OUTDIR / "report_index.html"
index_path.write_text(index_html, encoding="utf-8")

manifest = {
    "status": "PASS",
    "promoter_upstream_bp": PROMOTER_UPSTREAM,
    "promoter_downstream_bp": PROMOTER_DOWNSTREAM,
    "nearby_distance_bp": NEARBY_DISTANCE,
    "inputs": {
        "differential_methylation_summary": str(CONTRAST_SUMMARY),
        "gene_annotation": str(GENE_ANNOTATION),
    },
    "outputs": {
        "annotation_summary": str(summary_out),
        "combined_gene_level_summary": str(combined_gene_out),
        "report_index": str(index_path),
        "contrast_outputs": all_contrast_outputs,
    },
    "contrast_count": len(contrast_report_rows),
    "total_significant_cytosines": sum(int(row["significant_cytosines"]) for row in contrast_report_rows),
    "total_significant_genes": sum(int(row["significant_genes"]) for row in contrast_report_rows),
    "total_candidate_regions": sum(int(row["candidate_regions"]) for row in contrast_report_rows),
}

write_json(OUTDIR / "differential_methylation_annotation_manifest.json", manifest)

print("Differential methylation annotation complete.")
print(f"Contrasts: {len(contrast_report_rows)}")
print(f"Significant cytosines: {manifest['total_significant_cytosines']}")
print(f"Significant genes: {manifest['total_significant_genes']}")
print(f"Candidate regions: {manifest['total_candidate_regions']}")
print(f"Outputs written to: {OUTDIR}")