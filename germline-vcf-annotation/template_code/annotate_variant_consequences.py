#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("annotate_variant_consequences")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATED_PATHS = Path("validate_germline_vcf_inputs/validated_paths.tsv")

DEFAULTS = {
    "NORMALIZED_VARIANTS": "normalize_and_split_variants/normalized_variants.tsv",
    "GENE_ANNOTATION": "input/annotation/gene_annotation.gtf",
    "REGULATORY_REGIONS": "input/annotation/regulatory_regions.bed",
}

CONSEQUENCE_RANK = {
    "transcript_ablation": 1,
    "splice_acceptor_variant": 2,
    "splice_donor_variant": 2,
    "stop_gained": 3,
    "frameshift_variant": 4,
    "stop_lost": 5,
    "start_lost": 5,
    "inframe_insertion": 6,
    "inframe_deletion": 6,
    "missense_variant": 7,
    "protein_altering_variant": 7,
    "splice_region_variant": 8,
    "synonymous_variant": 12,
    "exon_variant": 13,
    "intron_variant": 16,
    "regulatory_region_variant": 18,
    "upstream_gene_variant": 19,
    "downstream_gene_variant": 20,
    "intergenic_variant": 25,
}

IMPACT_BY_CONSEQUENCE = {
    "transcript_ablation": "HIGH",
    "splice_acceptor_variant": "HIGH",
    "splice_donor_variant": "HIGH",
    "stop_gained": "HIGH",
    "frameshift_variant": "HIGH",
    "stop_lost": "HIGH",
    "start_lost": "HIGH",
    "inframe_insertion": "MODERATE",
    "inframe_deletion": "MODERATE",
    "missense_variant": "MODERATE",
    "protein_altering_variant": "MODERATE",
    "splice_region_variant": "MODERATE",
    "synonymous_variant": "LOW",
    "exon_variant": "LOW",
    "intron_variant": "MODIFIER",
    "regulatory_region_variant": "MODIFIER",
    "upstream_gene_variant": "MODIFIER",
    "downstream_gene_variant": "MODIFIER",
    "intergenic_variant": "MODIFIER",
}


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        paths["NORMALIZED_VARIANTS"] = input_value(data, "NORMALIZED_VARIANTS", paths["NORMALIZED_VARIANTS"])
        paths["GENE_ANNOTATION"] = input_value(data, "GENE_ANNOTATION", paths["GENE_ANNOTATION"])
        paths["REGULATORY_REGIONS"] = input_value(data, "REGULATORY_REGIONS", paths["REGULATORY_REGIONS"])

    if VALIDATED_PATHS.exists():
        with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                name = (row.get("name") or "").strip()
                path = (row.get("path") or "").strip()
                if name in {"GENE_ANNOTATION", "REGULATORY_REGIONS"} and path:
                    paths[name] = path

    return {key: Path(value) for key, value in paths.items()}


def read_tsv(path, required_columns=None):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")

        required_columns = required_columns or []
        missing = sorted(set(required_columns) - set(reader.fieldnames))
        if missing:
            raise SystemExit(f"{path} missing columns: {', '.join(missing)}")

        rows = [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return rows


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_gtf_attributes(text):
    return dict(re.findall(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"', text))


def parse_gtf(path):
    features = []
    if not path.exists():
        raise SystemExit(f"GTF annotation file does not exist: {path}")

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 9:
                continue

            chrom, source, feature_type, start, end, score, strand, frame, attrs_text = parts
            attrs = parse_gtf_attributes(attrs_text)
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            transcript_id = attrs.get("transcript_id", "")

            if not gene_id:
                continue

            features.append({
                "chrom": chrom,
                "start": int(start),
                "end": int(end),
                "feature_type": feature_type,
                "strand": strand,
                "gene_id": gene_id,
                "gene_name": gene_name,
                "transcript_id": transcript_id,
                "line_number": line_number,
            })

    return features


def parse_bed(path):
    regions = []
    if not path.exists():
        return regions

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom, start, end = parts[:3]
            name = parts[3] if len(parts) > 3 else f"region_{line_number}"
            region_type = parts[4] if len(parts) > 4 else "regulatory_region"
            try:
                start_1based = int(start) + 1
                end_1based = int(end)
            except ValueError:
                continue
            regions.append({
                "chrom": chrom,
                "start": start_1based,
                "end": end_1based,
                "name": name,
                "region_type": region_type,
            })

    return regions


def overlaps_position(row, pos):
    return row["start"] <= pos <= row["end"]


def distance_to_interval(row, pos):
    if row["start"] <= pos <= row["end"]:
        return 0
    if pos < row["start"]:
        return row["start"] - pos
    return pos - row["end"]


def choose_consequence(info_effect, overlaps, regulatory_hits, nearest_gene_distance):
    effect = (info_effect or "").strip()
    if effect and effect != ".":
        return effect

    feature_types = {row["feature_type"] for row in overlaps}
    if "exon" in feature_types:
        return "exon_variant"
    if "transcript" in feature_types or "gene" in feature_types:
        return "intron_variant"
    if regulatory_hits:
        return "regulatory_region_variant"
    if nearest_gene_distance != "" and nearest_gene_distance <= 5000:
        return "upstream_or_downstream_gene_variant"
    return "intergenic_variant"


def consequence_rank(consequence):
    if consequence == "upstream_or_downstream_gene_variant":
        return 19
    return CONSEQUENCE_RANK.get(consequence, 30)


def consequence_impact(consequence):
    if consequence == "upstream_or_downstream_gene_variant":
        return "MODIFIER"
    return IMPACT_BY_CONSEQUENCE.get(consequence, "MODIFIER")


def variant_span(pos, ref):
    start = int(pos)
    end = start + max(1, len(ref)) - 1
    return start, end


paths = resolve_paths()
issues = []

variants = read_tsv(
    paths["NORMALIZED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "variant_type"],
)
features = parse_gtf(paths["GENE_ANNOTATION"])
regulatory_regions = parse_bed(paths["REGULATORY_REGIONS"])

features_by_chrom = defaultdict(list)
genes_by_chrom = defaultdict(list)
for feature in features:
    features_by_chrom[feature["chrom"]].append(feature)
    if feature["feature_type"] == "gene":
        genes_by_chrom[feature["chrom"]].append(feature)

regulatory_by_chrom = defaultdict(list)
for region in regulatory_regions:
    regulatory_by_chrom[region["chrom"]].append(region)

annotated_rows = []
overlap_rows = []
regulatory_overlap_rows = []

for variant in variants:
    variant_id = variant["variant_id"]
    chrom = variant["chrom"]
    pos = int(variant["pos"])
    ref = variant["ref"]
    alt = variant["alt"]
    start, end = variant_span(pos, ref)

    point_overlaps = [
        feature
        for feature in features_by_chrom.get(chrom, [])
        if feature["start"] <= end and start <= feature["end"]
    ]
    gene_overlaps = [row for row in point_overlaps if row["feature_type"] == "gene"]
    exon_overlaps = [row for row in point_overlaps if row["feature_type"] == "exon"]
    transcript_overlaps = [row for row in point_overlaps if row["feature_type"] == "transcript"]

    regulatory_hits = [
        region
        for region in regulatory_by_chrom.get(chrom, [])
        if region["start"] <= end and start <= region["end"]
    ]

    nearest_gene = ""
    nearest_gene_id = ""
    nearest_gene_distance = ""
    nearest_candidates = genes_by_chrom.get(chrom, [])
    if nearest_candidates:
        nearest = min(nearest_candidates, key=lambda row: distance_to_interval(row, pos))
        nearest_gene = nearest["gene_name"]
        nearest_gene_id = nearest["gene_id"]
        nearest_gene_distance = distance_to_interval(nearest, pos)

    gene_names = sorted({row["gene_name"] for row in point_overlaps if row["gene_name"]})
    gene_ids = sorted({row["gene_id"] for row in point_overlaps if row["gene_id"]})
    transcript_ids = sorted({row["transcript_id"] for row in transcript_overlaps + exon_overlaps if row["transcript_id"]})

    info_gene = (variant.get("info_gene") or "").strip()
    if not gene_names and info_gene:
        gene_names = [info_gene]

    consequence = choose_consequence(
        variant.get("info_effect", ""),
        point_overlaps,
        regulatory_hits,
        nearest_gene_distance,
    )
    impact = consequence_impact(consequence)
    rank = consequence_rank(consequence)

    feature_context = "intergenic"
    if exon_overlaps:
        feature_context = "exonic"
    elif transcript_overlaps or gene_overlaps:
        feature_context = "genic_non_exonic"
    elif regulatory_hits:
        feature_context = "regulatory"

    for feature in point_overlaps:
        overlap_rows.append({
            "variant_id": variant_id,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "feature_type": feature["feature_type"],
            "gene_id": feature["gene_id"],
            "gene_name": feature["gene_name"],
            "transcript_id": feature["transcript_id"],
            "feature_start": feature["start"],
            "feature_end": feature["end"],
            "strand": feature["strand"],
        })

    for region in regulatory_hits:
        regulatory_overlap_rows.append({
            "variant_id": variant_id,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "region_name": region["name"],
            "region_type": region["region_type"],
            "region_start": region["start"],
            "region_end": region["end"],
        })

    annotated_rows.append({
        **variant,
        "gene_id": ";".join(gene_ids),
        "gene_name": ";".join(gene_names),
        "transcript_id": ";".join(transcript_ids),
        "feature_context": feature_context,
        "consequence": consequence,
        "impact": impact,
        "consequence_rank": rank,
        "overlaps_gene": "yes" if gene_overlaps else "no",
        "overlaps_exon": "yes" if exon_overlaps else "no",
        "overlaps_transcript": "yes" if transcript_overlaps else "no",
        "overlaps_regulatory_region": "yes" if regulatory_hits else "no",
        "regulatory_regions": ";".join(sorted({row["name"] for row in regulatory_hits})),
        "nearest_gene_id": nearest_gene_id,
        "nearest_gene_name": nearest_gene,
        "nearest_gene_distance": nearest_gene_distance,
    })

annotated_fields = list(variants[0].keys()) + [
    "gene_id",
    "gene_name",
    "transcript_id",
    "feature_context",
    "consequence",
    "impact",
    "consequence_rank",
    "overlaps_gene",
    "overlaps_exon",
    "overlaps_transcript",
    "overlaps_regulatory_region",
    "regulatory_regions",
    "nearest_gene_id",
    "nearest_gene_name",
    "nearest_gene_distance",
]

overlap_fields = [
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "feature_type",
    "gene_id",
    "gene_name",
    "transcript_id",
    "feature_start",
    "feature_end",
    "strand",
]

regulatory_fields = [
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "region_name",
    "region_type",
    "region_start",
    "region_end",
]

write_table(OUTDIR / "annotated_variant_consequences.tsv", annotated_rows, annotated_fields)
write_table(OUTDIR / "variant_feature_overlaps.tsv", overlap_rows, overlap_fields)
write_table(OUTDIR / "variant_regulatory_overlaps.tsv", regulatory_overlap_rows, regulatory_fields)

consequence_counts = Counter(row["consequence"] for row in annotated_rows)
impact_counts = Counter(row["impact"] for row in annotated_rows)
gene_counts = Counter()
for row in annotated_rows:
    for gene in str(row["gene_name"]).split(";"):
        if gene:
            gene_counts[gene] += 1

write_table(
    OUTDIR / "consequence_summary.tsv",
    [{"consequence": key, "variant_count": value} for key, value in sorted(consequence_counts.items())],
    ["consequence", "variant_count"],
)
write_table(
    OUTDIR / "impact_summary.tsv",
    [{"impact": key, "variant_count": value} for key, value in sorted(impact_counts.items())],
    ["impact", "variant_count"],
)
write_table(
    OUTDIR / "gene_consequence_summary.tsv",
    [{"gene_name": key, "variant_count": value} for key, value in sorted(gene_counts.items())],
    ["gene_name", "variant_count"],
)

if not issues:
    issues = [{
        "severity": "PASS",
        "section": "ALL",
        "item": "",
        "message": "No variant consequence annotation issues found",
    }]

write_table(
    OUTDIR / "consequence_annotation_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

status = "FAIL" if any(row["severity"] == "ERROR" for row in issues) else (
    "WARNING" if any(row["severity"] == "WARNING" for row in issues) else "PASS"
)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "variants_annotated", "value": len(annotated_rows)},
    {"metric": "feature_overlap_rows", "value": len(overlap_rows)},
    {"metric": "regulatory_overlap_rows", "value": len(regulatory_overlap_rows)},
    {"metric": "genes_with_variants", "value": len(gene_counts)},
    {"metric": "high_impact_variants", "value": impact_counts.get("HIGH", 0)},
    {"metric": "moderate_impact_variants", "value": impact_counts.get("MODERATE", 0)},
    {"metric": "low_impact_variants", "value": impact_counts.get("LOW", 0)},
    {"metric": "modifier_impact_variants", "value": impact_counts.get("MODIFIER", 0)},
]
write_table(OUTDIR / "consequence_annotation_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "consequence_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "annotated_variant_consequences": str(OUTDIR / "annotated_variant_consequences.tsv"),
            "variant_feature_overlaps": str(OUTDIR / "variant_feature_overlaps.tsv"),
            "variant_regulatory_overlaps": str(OUTDIR / "variant_regulatory_overlaps.tsv"),
            "consequence_summary": str(OUTDIR / "consequence_summary.tsv"),
            "impact_summary": str(OUTDIR / "impact_summary.tsv"),
            "gene_consequence_summary": str(OUTDIR / "gene_consequence_summary.tsv"),
            "summary": str(OUTDIR / "consequence_annotation_summary.tsv"),
            "issues": str(OUTDIR / "consequence_annotation_issues.csv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
consequence_html = "".join(
    f"<tr><td>{html.escape(key)}</td><td>{value}</td></tr>"
    for key, value in sorted(consequence_counts.items())
)
impact_html = "".join(
    f"<tr><td>{html.escape(key)}</td><td>{value}</td></tr>"
    for key, value in sorted(impact_counts.items())
)
issue_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['section'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issues
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Variant consequence annotation</title></head>
<body>
  <h1>Variant consequence annotation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Consequences</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Consequence</th><th>Variant count</th></tr></thead>
    <tbody>{consequence_html}</tbody>
  </table>

  <h2>Impacts</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Impact</th><th>Variant count</th></tr></thead>
    <tbody>{impact_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="annotated_variant_consequences.tsv">annotated_variant_consequences.tsv</a></li>
    <li><a href="variant_feature_overlaps.tsv">variant_feature_overlaps.tsv</a></li>
    <li><a href="variant_regulatory_overlaps.tsv">variant_regulatory_overlaps.tsv</a></li>
    <li><a href="consequence_summary.tsv">consequence_summary.tsv</a></li>
    <li><a href="impact_summary.tsv">impact_summary.tsv</a></li>
    <li><a href="gene_consequence_summary.tsv">gene_consequence_summary.tsv</a></li>
    <li><a href="consequence_annotation_summary.tsv">consequence_annotation_summary.tsv</a></li>
    <li><a href="consequence_annotation_manifest.json">consequence_annotation_manifest.json</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr></thead>
    <tbody>{issue_html}</tbody>
  </table>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Variant consequence annotation complete.")
print(f"Status: {status}")
print(f"Variants annotated: {len(annotated_rows)}")
print(f"Feature overlap rows: {len(overlap_rows)}")
print(f"Regulatory overlap rows: {len(regulatory_overlap_rows)}")
print(f"High impact variants: {impact_counts.get('HIGH', 0)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Variant consequence annotation failed. See {OUTDIR / 'consequence_annotation_issues.csv'}")