#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("annotate_sv_genomic_context")
OUTDIR.mkdir(parents=True, exist_ok=True)

SV_TABLE = Path("normalize_and_classify_svs/normalized_structural_variants.tsv")
GENE_TABLE = Path("check_structural_annotation_resources/gene_annotation_genes.tsv")
CYTOBANDS = Path("check_structural_annotation_resources/cytobands.tsv")
REPEATS = Path("check_structural_annotation_resources/repeat_regions.tsv")
SEGDUPS = Path("check_structural_annotation_resources/segmental_duplications.tsv")

ANNOTATED_SVS = OUTDIR / "annotated_structural_variants.tsv"
GENE_OVERLAPS = OUTDIR / "sv_gene_overlaps.tsv"
BREAKPOINT_CONTEXT = OUTDIR / "sv_breakpoint_context.tsv"
CYTOBAND_OVERLAPS = OUTDIR / "sv_cytoband_overlaps.tsv"
REPEAT_OVERLAPS = OUTDIR / "sv_repeat_region_overlaps.tsv"
SEGDUP_OVERLAPS = OUTDIR / "sv_segmental_duplication_overlaps.tsv"
GENE_DISRUPTION_SUMMARY = OUTDIR / "gene_disruption_summary.tsv"
CONTEXT_SUMMARY = OUTDIR / "sv_genomic_context_summary.tsv"
ISSUES = OUTDIR / "context_annotation_issues.csv"
MANIFEST = OUTDIR / "context_annotation_manifest.json"
REPORT = OUTDIR / "report.html"

BREAKPOINT_WINDOW_BP = 10000


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []

        rows = []
        for row in reader:
            clean = {key: (value or "").strip() for key, value in row.items()}
            if any(clean.values()):
                rows.append(clean)

        return rows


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


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, item, row, message):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def to_int(value):
    try:
        if value in (None, "", ".", "NA"):
            return None
        return int(float(str(value)))
    except Exception:
        return None


def to_float(value):
    try:
        if value in (None, "", ".", "NA"):
            return None
        return float(str(value))
    except Exception:
        return None


def split_list(value):
    if not value:
        return []
    return [item.strip() for item in str(value).replace(",", ";").split(";") if item.strip()]


def overlap_bp(start_a, end_a, start_b, end_b):
    if start_a is None or end_a is None or start_b is None or end_b is None:
        return 0

    lo = max(start_a, start_b)
    hi = min(end_a, end_b)

    if hi < lo:
        return 0

    return hi - lo + 1


def distance_to_interval(pos_or_start, end_or_none, start_b, end_b):
    if pos_or_start is None or start_b is None or end_b is None:
        return None

    start_a = pos_or_start
    end_a = end_or_none if end_or_none is not None else pos_or_start

    if overlap_bp(start_a, end_a, start_b, end_b) > 0:
        return 0

    if end_a < start_b:
        return start_b - end_a

    return start_a - end_b


def event_interval(row):
    start = to_int(row.get("start"))
    end = to_int(row.get("end"))
    svtype = row.get("svtype", "").upper()

    if start is None:
        return None, None

    if svtype in {"BND", "TRA"}:
        return start, start

    if end is None:
        return start, start

    return min(start, end), max(start, end)


def breakpoints_for_sv(row):
    svtype = row.get("svtype", "").upper()
    chrom = row.get("chrom", "")
    start = to_int(row.get("start"))
    end = to_int(row.get("end"))

    breakpoints = []

    if chrom and start is not None:
        breakpoints.append({
            "breakpoint_label": "left_or_primary",
            "chrom": chrom,
            "pos": start,
        })

    if svtype not in {"BND", "TRA", "INS"} and chrom and end is not None and end != start:
        breakpoints.append({
            "breakpoint_label": "right",
            "chrom": chrom,
            "pos": end,
        })

    mate_chrom = row.get("mate_chrom", "")
    mate_pos = to_int(row.get("mate_pos"))

    if svtype in {"BND", "TRA"} and mate_chrom and mate_pos is not None:
        breakpoints.append({
            "breakpoint_label": "mate",
            "chrom": mate_chrom,
            "pos": mate_pos,
        })

    return breakpoints


def load_genes(rows):
    genes = []
    for row in rows:
        start = to_int(row.get("start"))
        end = to_int(row.get("end"))
        if start is None or end is None:
            continue

        genes.append({
            "gene_id": row.get("gene_id", ""),
            "gene_name": row.get("gene_name", row.get("gene_id", "")),
            "chrom": row.get("chrom", ""),
            "start": start,
            "end": end,
            "strand": row.get("strand", ""),
            "gene_biotype": row.get("gene_biotype", ""),
            "transcript_count": row.get("transcript_count", ""),
            "exon_count": row.get("exon_count", ""),
            "transcript_ids": row.get("transcript_ids", ""),
        })

    return genes


def load_interval_rows(rows, kind):
    intervals = []

    for row in rows:
        start = to_int(row.get("start"))
        end = to_int(row.get("end"))
        if start is None or end is None:
            continue

        item = {
            "chrom": row.get("chrom", ""),
            "start": start,
            "end": end,
            "name": row.get("name", row.get("cytoband", "")),
            "length_bp": end - start + 1,
        }

        if kind == "cytoband":
            item["cytoband"] = row.get("cytoband", "")
            item["stain"] = row.get("stain", "")
        elif kind == "repeat":
            item["class"] = row.get("class", "")
            item["score"] = row.get("score", "")
        elif kind == "segdup":
            item["other_chrom"] = row.get("other_chrom", "")
            item["other_start"] = row.get("other_start", "")
            item["other_end"] = row.get("other_end", "")
            item["identity"] = row.get("identity", "")

        intervals.append(item)

    return intervals


def interval_overlaps(chrom, start, end, intervals):
    hits = []
    for item in intervals:
        if item["chrom"] != chrom:
            continue

        bp = overlap_bp(start, end, item["start"], item["end"])
        if bp > 0:
            hit = dict(item)
            hit["overlap_bp"] = bp
            hits.append(hit)

    return hits


def nearest_genes(chrom, start, end, genes, max_distance=None):
    candidates = []

    for gene in genes:
        if gene["chrom"] != chrom:
            continue

        dist = distance_to_interval(start, end, gene["start"], gene["end"])
        if dist is None:
            continue

        if max_distance is None or dist <= max_distance:
            candidates.append((dist, gene))

    candidates.sort(key=lambda item: (item[0], item[1]["gene_name"]))
    return candidates


def classify_gene_overlap(sv_start, sv_end, gene_start, gene_end):
    bp = overlap_bp(sv_start, sv_end, gene_start, gene_end)

    if bp == 0:
        return "none"

    if sv_start <= gene_start and sv_end >= gene_end:
        return "whole_gene"

    if sv_start > gene_start and sv_end < gene_end:
        return "intragenic"

    return "partial_gene"


def predicted_effect(svtype, direct_genes, breakpoint_genes):
    svtype = svtype.upper()

    if direct_genes:
        if svtype == "DEL":
            return "gene_deletion_or_partial_loss"
        if svtype in {"DUP", "CNV"}:
            return "gene_duplication_or_copy_gain"
        if svtype == "INV":
            return "intragenic_or_gene_spanning_inversion"
        if svtype == "INS":
            return "insertion_within_or_near_gene"
        if svtype in {"BND", "TRA"}:
            return "breakend_gene_disruption_or_fusion_candidate"
        return "gene_overlapping_structural_variant"

    if breakpoint_genes:
        if svtype in {"BND", "TRA"}:
            return "breakpoint_near_gene_or_fusion_candidate"
        return "breakpoint_near_gene"

    return "intergenic_or_no_gene_context"


def genomic_context_label(direct_genes, breakpoint_genes, repeat_hits, segdup_hits):
    labels = []

    if direct_genes:
        labels.append("gene_overlap")
    elif breakpoint_genes:
        labels.append("breakpoint_near_gene")
    else:
        labels.append("intergenic")

    if repeat_hits:
        labels.append("repeat_overlap")

    if segdup_hits:
        labels.append("segmental_duplication_overlap")

    return ";".join(labels)


def safe_join(items):
    return ";".join(sorted({str(item) for item in items if str(item).strip()}))


sv_rows = read_tsv(SV_TABLE)
gene_rows = load_genes(read_tsv(GENE_TABLE))
cytoband_rows = load_interval_rows(read_tsv(CYTOBANDS), "cytoband")
repeat_rows = load_interval_rows(read_tsv(REPEATS), "repeat")
segdup_rows = load_interval_rows(read_tsv(SEGDUPS), "segdup")

issues = []

if not sv_rows:
    add_issue(issues, "ERROR", str(SV_TABLE), "", "Normalized structural variant table is missing or empty")

if not gene_rows:
    add_issue(issues, "ERROR", str(GENE_TABLE), "", "Gene annotation table is missing or empty")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(ISSUES, issues, ["severity", "item", "row", "message"])
    raise SystemExit(f"SV genomic context annotation failed. See {ISSUES}")

annotated_rows = []
gene_overlap_rows = []
breakpoint_rows = []
cytoband_overlap_rows = []
repeat_overlap_rows = []
segdup_overlap_rows = []

for row_index, sv in enumerate(sv_rows, start=2):
    variant_id = sv.get("variant_id", "")
    event_id = sv.get("event_id", variant_id)
    svtype = sv.get("svtype", "").upper()
    sv_class = sv.get("sv_class", "")
    chrom = sv.get("chrom", "")
    start, end = event_interval(sv)

    if start is None:
        add_issue(issues, "WARNING", "normalized_structural_variants", row_index, f"Missing start coordinate for {variant_id}")
        continue

    direct_gene_hits = []
    gene_hits = interval_overlaps(chrom, start, end, gene_rows)

    for gene in gene_hits:
        overlap_type = classify_gene_overlap(start, end, gene["start"], gene["end"])
        direct_gene_hits.append(gene)

        gene_overlap_rows.append({
            "variant_id": variant_id,
            "event_id": event_id,
            "svtype": svtype,
            "sv_class": sv_class,
            "chrom": chrom,
            "start": start,
            "end": end,
            "gene_id": gene["gene_id"],
            "gene_name": gene["gene_name"],
            "gene_chrom": gene["chrom"],
            "gene_start": gene["start"],
            "gene_end": gene["end"],
            "strand": gene["strand"],
            "gene_biotype": gene["gene_biotype"],
            "transcript_count": gene["transcript_count"],
            "exon_count": gene["exon_count"],
            "overlap_bp": gene["overlap_bp"],
            "overlap_type": overlap_type,
        })

    breakpoint_gene_names = []
    breakpoint_gene_ids = []

    for bp in breakpoints_for_sv(sv):
        bp_start = max(1, bp["pos"] - BREAKPOINT_WINDOW_BP)
        bp_end = bp["pos"] + BREAKPOINT_WINDOW_BP
        nearby = nearest_genes(bp["chrom"], bp_start, bp_end, gene_rows, max_distance=BREAKPOINT_WINDOW_BP)

        if not nearby:
            breakpoint_rows.append({
                "variant_id": variant_id,
                "event_id": event_id,
                "svtype": svtype,
                "breakpoint_label": bp["breakpoint_label"],
                "chrom": bp["chrom"],
                "pos": bp["pos"],
                "window_start": bp_start,
                "window_end": bp_end,
                "gene_id": "",
                "gene_name": "",
                "distance_bp": "",
                "context": "no_gene_within_window",
            })
            continue

        for distance, gene in nearby:
            context = "breakpoint_inside_gene" if distance == 0 else "breakpoint_near_gene"
            breakpoint_gene_names.append(gene["gene_name"])
            breakpoint_gene_ids.append(gene["gene_id"])

            breakpoint_rows.append({
                "variant_id": variant_id,
                "event_id": event_id,
                "svtype": svtype,
                "breakpoint_label": bp["breakpoint_label"],
                "chrom": bp["chrom"],
                "pos": bp["pos"],
                "window_start": bp_start,
                "window_end": bp_end,
                "gene_id": gene["gene_id"],
                "gene_name": gene["gene_name"],
                "distance_bp": distance,
                "context": context,
            })

    cytoband_hits = interval_overlaps(chrom, start, end, cytoband_rows)
    for hit in cytoband_hits:
        cytoband_overlap_rows.append({
            "variant_id": variant_id,
            "event_id": event_id,
            "svtype": svtype,
            "chrom": chrom,
            "start": start,
            "end": end,
            "cytoband": hit.get("cytoband", hit.get("name", "")),
            "stain": hit.get("stain", ""),
            "cytoband_start": hit["start"],
            "cytoband_end": hit["end"],
            "overlap_bp": hit["overlap_bp"],
        })

    repeat_hits = interval_overlaps(chrom, start, end, repeat_rows)
    for hit in repeat_hits:
        repeat_overlap_rows.append({
            "variant_id": variant_id,
            "event_id": event_id,
            "svtype": svtype,
            "chrom": chrom,
            "start": start,
            "end": end,
            "repeat_name": hit.get("name", ""),
            "repeat_class": hit.get("class", ""),
            "repeat_score": hit.get("score", ""),
            "repeat_start": hit["start"],
            "repeat_end": hit["end"],
            "overlap_bp": hit["overlap_bp"],
        })

    segdup_hits = interval_overlaps(chrom, start, end, segdup_rows)
    for hit in segdup_hits:
        segdup_overlap_rows.append({
            "variant_id": variant_id,
            "event_id": event_id,
            "svtype": svtype,
            "chrom": chrom,
            "start": start,
            "end": end,
            "segdup_name": hit.get("name", ""),
            "segdup_start": hit["start"],
            "segdup_end": hit["end"],
            "other_chrom": hit.get("other_chrom", ""),
            "other_start": hit.get("other_start", ""),
            "other_end": hit.get("other_end", ""),
            "identity": hit.get("identity", ""),
            "overlap_bp": hit["overlap_bp"],
        })

    nearest = nearest_genes(chrom, start, end, gene_rows)
    nearest_gene_name = ""
    nearest_gene_id = ""
    nearest_gene_distance = ""

    if nearest:
        nearest_gene_distance, nearest_gene = nearest[0]
        nearest_gene_name = nearest_gene["gene_name"]
        nearest_gene_id = nearest_gene["gene_id"]

    direct_gene_names = [gene["gene_name"] for gene in direct_gene_hits]
    direct_gene_ids = [gene["gene_id"] for gene in direct_gene_hits]

    annotated = dict(sv)
    annotated.update({
        "context_start": start,
        "context_end": end,
        "overlapping_gene_count": len(set(direct_gene_names)),
        "overlapping_gene_ids": safe_join(direct_gene_ids),
        "overlapping_genes": safe_join(direct_gene_names),
        "breakpoint_gene_count": len(set(breakpoint_gene_names)),
        "breakpoint_gene_ids": safe_join(breakpoint_gene_ids),
        "breakpoint_genes": safe_join(breakpoint_gene_names),
        "nearest_gene_id": nearest_gene_id,
        "nearest_gene_name": nearest_gene_name,
        "nearest_gene_distance_bp": nearest_gene_distance,
        "cytobands": safe_join(hit.get("cytoband", hit.get("name", "")) for hit in cytoband_hits),
        "repeat_overlap": "yes" if repeat_hits else "no",
        "repeat_regions": safe_join(hit.get("name", "") for hit in repeat_hits),
        "repeat_classes": safe_join(hit.get("class", "") for hit in repeat_hits),
        "segmental_duplication_overlap": "yes" if segdup_hits else "no",
        "segmental_duplications": safe_join(hit.get("name", "") for hit in segdup_hits),
        "genomic_context": genomic_context_label(direct_gene_hits, breakpoint_gene_names, repeat_hits, segdup_hits),
        "predicted_structural_effect": predicted_effect(svtype, direct_gene_hits, breakpoint_gene_names),
    })

    annotated_rows.append(annotated)

annotated_fields = [
    "variant_id",
    "original_id",
    "record_index",
    "vcf_row",
    "event_id",
    "mate_id",
    "chrom",
    "start",
    "end",
    "context_start",
    "context_end",
    "ref",
    "alt",
    "svtype",
    "sv_class",
    "length_bp",
    "abs_length_bp",
    "size_class",
    "qual",
    "filter",
    "caller",
    "precision",
    "cipos",
    "ciend",
    "support",
    "mate_chrom",
    "mate_pos",
    "sample_count",
    "carrier_sample_count",
    "carrier_samples",
    "is_breakend",
    "overlapping_gene_count",
    "overlapping_gene_ids",
    "overlapping_genes",
    "breakpoint_gene_count",
    "breakpoint_gene_ids",
    "breakpoint_genes",
    "nearest_gene_id",
    "nearest_gene_name",
    "nearest_gene_distance_bp",
    "cytobands",
    "repeat_overlap",
    "repeat_regions",
    "repeat_classes",
    "segmental_duplication_overlap",
    "segmental_duplications",
    "genomic_context",
    "predicted_structural_effect",
    "info",
]

write_tsv(ANNOTATED_SVS, annotated_rows, annotated_fields)

write_tsv(
    GENE_OVERLAPS,
    gene_overlap_rows,
    [
        "variant_id",
        "event_id",
        "svtype",
        "sv_class",
        "chrom",
        "start",
        "end",
        "gene_id",
        "gene_name",
        "gene_chrom",
        "gene_start",
        "gene_end",
        "strand",
        "gene_biotype",
        "transcript_count",
        "exon_count",
        "overlap_bp",
        "overlap_type",
    ],
)

write_tsv(
    BREAKPOINT_CONTEXT,
    breakpoint_rows,
    [
        "variant_id",
        "event_id",
        "svtype",
        "breakpoint_label",
        "chrom",
        "pos",
        "window_start",
        "window_end",
        "gene_id",
        "gene_name",
        "distance_bp",
        "context",
    ],
)

write_tsv(
    CYTOBAND_OVERLAPS,
    cytoband_overlap_rows,
    [
        "variant_id",
        "event_id",
        "svtype",
        "chrom",
        "start",
        "end",
        "cytoband",
        "stain",
        "cytoband_start",
        "cytoband_end",
        "overlap_bp",
    ],
)

write_tsv(
    REPEAT_OVERLAPS,
    repeat_overlap_rows,
    [
        "variant_id",
        "event_id",
        "svtype",
        "chrom",
        "start",
        "end",
        "repeat_name",
        "repeat_class",
        "repeat_score",
        "repeat_start",
        "repeat_end",
        "overlap_bp",
    ],
)

write_tsv(
    SEGDUP_OVERLAPS,
    segdup_overlap_rows,
    [
        "variant_id",
        "event_id",
        "svtype",
        "chrom",
        "start",
        "end",
        "segdup_name",
        "segdup_start",
        "segdup_end",
        "other_chrom",
        "other_start",
        "other_end",
        "identity",
        "overlap_bp",
    ],
)

effect_counts = Counter(row["predicted_structural_effect"] for row in annotated_rows)
context_counts = Counter(row["genomic_context"] for row in annotated_rows)
svtype_counts = Counter(row["svtype"] for row in annotated_rows)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "annotated_structural_variants", "value": len(annotated_rows)},
    {"metric": "variants_with_gene_overlap", "value": sum(int(row["overlapping_gene_count"]) > 0 for row in annotated_rows)},
    {"metric": "variants_with_breakpoint_gene_context", "value": sum(int(row["breakpoint_gene_count"]) > 0 for row in annotated_rows)},
    {"metric": "variants_with_repeat_overlap", "value": sum(row["repeat_overlap"] == "yes" for row in annotated_rows)},
    {"metric": "variants_with_segmental_duplication_overlap", "value": sum(row["segmental_duplication_overlap"] == "yes" for row in annotated_rows)},
    {"metric": "gene_overlap_rows", "value": len(gene_overlap_rows)},
    {"metric": "breakpoint_context_rows", "value": len(breakpoint_rows)},
    {"metric": "cytoband_overlap_rows", "value": len(cytoband_overlap_rows)},
    {"metric": "repeat_overlap_rows", "value": len(repeat_overlap_rows)},
    {"metric": "segmental_duplication_overlap_rows", "value": len(segdup_overlap_rows)},
]

for key, value in sorted(svtype_counts.items()):
    summary_rows.append({"metric": f"svtype_{key}", "value": value})

write_tsv(CONTEXT_SUMMARY, summary_rows, ["metric", "value"])

gene_effect_rows = []
gene_to_events = defaultdict(list)

for row in gene_overlap_rows:
    gene_to_events[row["gene_name"]].append(row)

for gene_name, rows in sorted(gene_to_events.items()):
    svtypes = Counter(row["svtype"] for row in rows)
    events = sorted({row["event_id"] for row in rows})
    variants = sorted({row["variant_id"] for row in rows})
    overlap_types = sorted({row["overlap_type"] for row in rows})

    gene_effect_rows.append({
        "gene_name": gene_name,
        "gene_id": rows[0]["gene_id"],
        "variant_count": len(variants),
        "event_count": len(events),
        "svtypes": safe_join(svtypes.keys()),
        "overlap_types": safe_join(overlap_types),
        "events": ";".join(events),
        "variants": ";".join(variants),
    })

write_tsv(
    GENE_DISRUPTION_SUMMARY,
    gene_effect_rows,
    [
        "gene_name",
        "gene_id",
        "variant_count",
        "event_count",
        "svtypes",
        "overlap_types",
        "events",
        "variants",
    ],
)

write_csv(ISSUES, issues, ["severity", "item", "row", "message"])

manifest = {
    "status": "PASS",
    "inputs": {
        "normalized_structural_variants": str(SV_TABLE),
        "gene_annotation_genes": str(GENE_TABLE),
        "cytobands": str(CYTOBANDS),
        "repeat_regions": str(REPEATS),
        "segmental_duplications": str(SEGDUPS),
    },
    "outputs": {
        "annotated_structural_variants": str(ANNOTATED_SVS),
        "sv_gene_overlaps": str(GENE_OVERLAPS),
        "sv_breakpoint_context": str(BREAKPOINT_CONTEXT),
        "sv_cytoband_overlaps": str(CYTOBAND_OVERLAPS),
        "sv_repeat_region_overlaps": str(REPEAT_OVERLAPS),
        "sv_segmental_duplication_overlaps": str(SEGDUP_OVERLAPS),
        "gene_disruption_summary": str(GENE_DISRUPTION_SUMMARY),
        "sv_genomic_context_summary": str(CONTEXT_SUMMARY),
        "context_annotation_issues": str(ISSUES),
        "report": str(REPORT),
    },
}

MANIFEST.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

effect_html = []
for effect, count in sorted(effect_counts.items()):
    effect_html.append(f"<li>{html.escape(effect)}: <code>{count}</code></li>")

top_gene_rows = []
for row in gene_effect_rows[:20]:
    top_gene_rows.append(
        "<tr>"
        f"<td>{html.escape(row['gene_name'])}</td>"
        f"<td>{html.escape(str(row['variant_count']))}</td>"
        f"<td>{html.escape(row['svtypes'])}</td>"
        f"<td>{html.escape(row['overlap_types'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SV genomic context annotation</title>
</head>
<body>
  <h1>SV genomic context annotation</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Annotated structural variants: <code>{len(annotated_rows)}</code></li>
    <li>Variants with gene overlap: <code>{sum(int(row["overlapping_gene_count"]) > 0 for row in annotated_rows)}</code></li>
    <li>Variants with breakpoint gene context: <code>{sum(int(row["breakpoint_gene_count"]) > 0 for row in annotated_rows)}</code></li>
    <li>Variants with repeat overlap: <code>{sum(row["repeat_overlap"] == "yes" for row in annotated_rows)}</code></li>
    <li>Variants with segmental duplication overlap: <code>{sum(row["segmental_duplication_overlap"] == "yes" for row in annotated_rows)}</code></li>
  </ul>

  <h2>Predicted Structural Effects</h2>
  <ul>
    {''.join(effect_html)}
  </ul>

  <h2>Gene Overlap Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Gene</th>
        <th>Variant count</th>
        <th>SV types</th>
        <th>Overlap types</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_gene_rows)}
    </tbody>
  </table>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="annotated_structural_variants.tsv">annotated_structural_variants.tsv</a></li>
    <li><a href="sv_gene_overlaps.tsv">sv_gene_overlaps.tsv</a></li>
    <li><a href="sv_breakpoint_context.tsv">sv_breakpoint_context.tsv</a></li>
    <li><a href="sv_cytoband_overlaps.tsv">sv_cytoband_overlaps.tsv</a></li>
    <li><a href="sv_repeat_region_overlaps.tsv">sv_repeat_region_overlaps.tsv</a></li>
    <li><a href="sv_segmental_duplication_overlaps.tsv">sv_segmental_duplication_overlaps.tsv</a></li>
    <li><a href="gene_disruption_summary.tsv">gene_disruption_summary.tsv</a></li>
    <li><a href="sv_genomic_context_summary.tsv">sv_genomic_context_summary.tsv</a></li>
    <li><a href="context_annotation_issues.csv">context_annotation_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT.write_text(report_html, encoding="utf-8")

print("SV genomic context annotation complete.")
print("Status: PASS")
print(f"Annotated structural variants: {len(annotated_rows)}")
print(f"Gene overlap rows: {len(gene_overlap_rows)}")
print(f"Breakpoint context rows: {len(breakpoint_rows)}")
print(f"Outputs written to: {OUTDIR}")