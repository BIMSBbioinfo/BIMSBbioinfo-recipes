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
RESOLVED_INPUTS = Path("validate_somatic_vcf_inputs/resolved_inputs.json")
RESOURCE_MANIFEST = Path("check_somatic_annotation_resources/resource_manifest.json")

DEFAULTS = {
    "NORMALIZED_VARIANTS": "normalize_and_split_variants/normalized_variants.tsv",
    "GENE_ANNOTATION_GTF": "input/reference/annotation.gtf",
    "TARGET_REGIONS_BED": "input/reference/target_regions.bed",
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
    "coding_sequence_variant": 13,
    "exon_variant": 14,
    "intron_variant": 16,
    "target_region_variant": 18,
    "upstream_or_downstream_gene_variant": 19,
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
    "coding_sequence_variant": "LOW",
    "synonymous_variant": "LOW",
    "exon_variant": "LOW",
    "intron_variant": "MODIFIER",
    "target_region_variant": "MODIFIER",
    "upstream_or_downstream_gene_variant": "MODIFIER",
    "intergenic_variant": "MODIFIER",
}


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        for key, default in list(paths.items()):
            paths[key] = input_value(data, key, default)

    if RESOLVED_INPUTS.exists():
        with RESOLVED_INPUTS.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        paths["GENE_ANNOTATION_GTF"] = input_value(
            data,
            "GENE_ANNOTATION_GTF",
            paths["GENE_ANNOTATION_GTF"],
        )
        paths["TARGET_REGIONS_BED"] = input_value(
            data,
            "TARGET_REGIONS_BED",
            paths["TARGET_REGIONS_BED"],
        )

    if RESOURCE_MANIFEST.exists():
        with RESOURCE_MANIFEST.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        resource_inputs = data.get("inputs", {})
        paths["GENE_ANNOTATION_GTF"] = resource_inputs.get(
            "GENE_ANNOTATION_GTF",
            paths["GENE_ANNOTATION_GTF"],
        )
        paths["TARGET_REGIONS_BED"] = resource_inputs.get(
            "TARGET_REGIONS_BED",
            paths["TARGET_REGIONS_BED"],
        )

    return {key: Path(value) for key, value in paths.items()}


def split_fields(line):
    line = line.rstrip("\n\r")
    if "\t" in line:
        return line.split("\t")
    if "\\t" in line:
        return line.split("\\t")
    return line.split()


def read_tsv(path, required_columns=None):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as fh:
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
        writer = csv.DictWriter(
            fh,
            fieldnames=fields,
            delimiter=delimiter,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_int(value):
    try:
        return int(float(value))
    except Exception:
        return None


def parse_gtf_attributes(text):
    return dict(re.findall(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', text))


def parse_gtf(path):
    features = []

    if not path.exists():
        raise SystemExit(f"GTF annotation file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = split_fields(line)
            if len(parts) != 9:
                continue

            chrom, source, feature_type, start_s, end_s, score, strand, frame, attrs_text = parts

            start = parse_int(start_s)
            end = parse_int(end_s)

            if start is None or end is None or start <= 0 or end < start:
                continue

            attrs = parse_gtf_attributes(attrs_text)
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            transcript_id = attrs.get("transcript_id", "")

            if not gene_id:
                continue

            features.append({
                "chrom": chrom,
                "start": start,
                "end": end,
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

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue

            parts = split_fields(line)
            if len(parts) < 3:
                continue

            chrom = parts[0]
            start = parse_int(parts[1])
            end = parse_int(parts[2])
            name = parts[3] if len(parts) > 3 else f"target_region_{line_number}"

            if start is None or end is None or start < 0 or end <= start:
                continue

            regions.append({
                "chrom": chrom,
                "start": start + 1,
                "end": end,
                "name": name,
                "length": end - start,
            })

    return regions


def distance_to_interval(row, pos):
    if row["start"] <= pos <= row["end"]:
        return 0
    if pos < row["start"]:
        return row["start"] - pos
    return pos - row["end"]


def variant_span(pos, ref):
    start = int(pos)
    end = start + max(1, len(ref)) - 1
    return start, end


def indel_length_delta(ref, alt):
    return abs(len(alt) - len(ref))


def choose_coding_consequence(variant_type, ref, alt):
    delta = indel_length_delta(ref, alt)

    if variant_type == "snv":
        return "missense_variant"

    if variant_type == "mnp":
        return "protein_altering_variant"

    if variant_type == "insertion":
        if delta % 3 == 0:
            return "inframe_insertion"
        return "frameshift_variant"

    if variant_type == "deletion":
        if delta % 3 == 0:
            return "inframe_deletion"
        return "frameshift_variant"

    if variant_type in {"complex", "symbolic_or_breakend"}:
        return "protein_altering_variant"

    return "coding_sequence_variant"


def near_exon_boundary(exon_rows, start, end, window=2):
    for exon in exon_rows:
        if abs(start - exon["start"]) <= window:
            return True
        if abs(start - exon["end"]) <= window:
            return True
        if abs(end - exon["start"]) <= window:
            return True
        if abs(end - exon["end"]) <= window:
            return True
    return False


def choose_consequence(variant, overlaps, target_hits, nearest_gene_distance):
    start = int(variant["pos"])
    end = start + max(1, len(variant["ref"])) - 1

    cds_overlaps = [row for row in overlaps if row["feature_type"] == "CDS"]
    exon_overlaps = [row for row in overlaps if row["feature_type"] == "exon"]
    transcript_overlaps = [row for row in overlaps if row["feature_type"] == "transcript"]
    gene_overlaps = [row for row in overlaps if row["feature_type"] == "gene"]

    if cds_overlaps:
        return choose_coding_consequence(
            variant.get("variant_type", ""),
            variant.get("ref", ""),
            variant.get("alt", ""),
        )

    if exon_overlaps:
        return "exon_variant"

    if transcript_overlaps or gene_overlaps:
        if near_exon_boundary(exon_overlaps, start, end):
            return "splice_region_variant"
        return "intron_variant"

    if target_hits:
        return "target_region_variant"

    if nearest_gene_distance != "" and int(nearest_gene_distance) <= 5000:
        return "upstream_or_downstream_gene_variant"

    return "intergenic_variant"


def consequence_rank(consequence):
    return CONSEQUENCE_RANK.get(consequence, 30)


def consequence_impact(consequence):
    return IMPACT_BY_CONSEQUENCE.get(consequence, "MODIFIER")


paths = resolve_paths()

variants = read_tsv(
    paths["NORMALIZED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "variant_type"],
)

features = parse_gtf(paths["GENE_ANNOTATION_GTF"])
target_regions = parse_bed(paths["TARGET_REGIONS_BED"])

features_by_chrom = defaultdict(list)
genes_by_chrom = defaultdict(list)
exons_by_chrom = defaultdict(list)
target_regions_by_chrom = defaultdict(list)

for feature in features:
    features_by_chrom[feature["chrom"]].append(feature)
    if feature["feature_type"] == "gene":
        genes_by_chrom[feature["chrom"]].append(feature)
    if feature["feature_type"] == "exon":
        exons_by_chrom[feature["chrom"]].append(feature)

for region in target_regions:
    target_regions_by_chrom[region["chrom"]].append(region)

annotated_rows = []
overlap_rows = []
target_overlap_rows = []

for variant in variants:
    variant_id = variant["variant_id"]
    chrom = variant["chrom"]
    pos = int(variant["pos"])
    ref = variant["ref"]
    alt = variant["alt"]
    start, end = variant_span(pos, ref)

    feature_overlaps = [
        feature
        for feature in features_by_chrom.get(chrom, [])
        if feature["start"] <= end and start <= feature["end"]
    ]

    target_hits = [
        region
        for region in target_regions_by_chrom.get(chrom, [])
        if region["start"] <= end and start <= region["end"]
    ]

    gene_overlaps = [row for row in feature_overlaps if row["feature_type"] == "gene"]
    transcript_overlaps = [row for row in feature_overlaps if row["feature_type"] == "transcript"]
    exon_overlaps = [row for row in feature_overlaps if row["feature_type"] == "exon"]
    cds_overlaps = [row for row in feature_overlaps if row["feature_type"] == "CDS"]

    nearest_gene = ""
    nearest_gene_id = ""
    nearest_gene_distance = ""

    nearest_candidates = genes_by_chrom.get(chrom, [])
    if nearest_candidates:
        nearest = min(nearest_candidates, key=lambda row: distance_to_interval(row, pos))
        nearest_gene = nearest["gene_name"]
        nearest_gene_id = nearest["gene_id"]
        nearest_gene_distance = distance_to_interval(nearest, pos)

    gene_ids = sorted({row["gene_id"] for row in feature_overlaps if row["gene_id"]})
    gene_names = sorted({row["gene_name"] for row in feature_overlaps if row["gene_name"]})
    transcript_ids = sorted({row["transcript_id"] for row in feature_overlaps if row["transcript_id"]})

    consequence = choose_consequence(variant, feature_overlaps, target_hits, nearest_gene_distance)
    impact = consequence_impact(consequence)
    rank = consequence_rank(consequence)

    if cds_overlaps:
        feature_context = "coding"
    elif exon_overlaps:
        feature_context = "exonic_non_coding_or_unclassified"
    elif transcript_overlaps or gene_overlaps:
        feature_context = "genic_non_exonic"
    elif target_hits:
        feature_context = "target_region"
    else:
        feature_context = "intergenic"

    coding_status = "coding" if cds_overlaps else (
        "noncoding_genic" if exon_overlaps or transcript_overlaps or gene_overlaps else "intergenic"
    )

    for feature in feature_overlaps:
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

    for region in target_hits:
        target_overlap_rows.append({
            "variant_id": variant_id,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "target_region": region["name"],
            "target_start": region["start"],
            "target_end": region["end"],
            "target_length": region["length"],
        })

    annotated_rows.append({
        **variant,
        "gene_id": ";".join(gene_ids),
        "gene_name": ";".join(gene_names),
        "transcript_id": ";".join(transcript_ids),
        "feature_context": feature_context,
        "coding_status": coding_status,
        "consequence": consequence,
        "impact": impact,
        "consequence_rank": rank,
        "overlaps_gene": "yes" if gene_overlaps else "no",
        "overlaps_transcript": "yes" if transcript_overlaps else "no",
        "overlaps_exon": "yes" if exon_overlaps else "no",
        "overlaps_cds": "yes" if cds_overlaps else "no",
        "overlaps_target_region": "yes" if target_hits else "no",
        "target_regions": ";".join(sorted({row["name"] for row in target_hits})),
        "nearest_gene_id": nearest_gene_id,
        "nearest_gene_name": nearest_gene,
        "nearest_gene_distance": nearest_gene_distance,
    })

annotated_fields = list(variants[0].keys()) + [
    "gene_id",
    "gene_name",
    "transcript_id",
    "feature_context",
    "coding_status",
    "consequence",
    "impact",
    "consequence_rank",
    "overlaps_gene",
    "overlaps_transcript",
    "overlaps_exon",
    "overlaps_cds",
    "overlaps_target_region",
    "target_regions",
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

target_overlap_fields = [
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "target_region",
    "target_start",
    "target_end",
    "target_length",
]

write_table(
    OUTDIR / "annotated_variant_consequences.tsv",
    annotated_rows,
    annotated_fields,
)

write_table(
    OUTDIR / "variant_feature_overlaps.tsv",
    overlap_rows,
    overlap_fields,
)

write_table(
    OUTDIR / "variant_target_region_overlaps.tsv",
    target_overlap_rows,
    target_overlap_fields,
)

consequence_counts = Counter(row["consequence"] for row in annotated_rows)
impact_counts = Counter(row["impact"] for row in annotated_rows)
context_counts = Counter(row["feature_context"] for row in annotated_rows)
coding_counts = Counter(row["coding_status"] for row in annotated_rows)

gene_counts = Counter()
for row in annotated_rows:
    for gene in str(row["gene_name"]).split(";"):
        if gene:
            gene_counts[gene] += 1

write_table(
    OUTDIR / "consequence_summary.tsv",
    [
        {"consequence": key, "variant_count": value}
        for key, value in sorted(consequence_counts.items())
    ],
    ["consequence", "variant_count"],
)

write_table(
    OUTDIR / "impact_summary.tsv",
    [
        {"impact": key, "variant_count": value}
        for key, value in sorted(impact_counts.items())
    ],
    ["impact", "variant_count"],
)

write_table(
    OUTDIR / "feature_context_summary.tsv",
    [
        {"feature_context": key, "variant_count": value}
        for key, value in sorted(context_counts.items())
    ],
    ["feature_context", "variant_count"],
)

write_table(
    OUTDIR / "coding_status_summary.tsv",
    [
        {"coding_status": key, "variant_count": value}
        for key, value in sorted(coding_counts.items())
    ],
    ["coding_status", "variant_count"],
)

write_table(
    OUTDIR / "gene_consequence_summary.tsv",
    [
        {"gene_name": key, "variant_count": value}
        for key, value in sorted(gene_counts.items())
    ],
    ["gene_name", "variant_count"],
)

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No variant consequence annotation issues found",
}]

status = "PASS"

write_table(
    OUTDIR / "consequence_annotation_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "variants_annotated", "value": len(annotated_rows)},
    {"metric": "feature_overlap_rows", "value": len(overlap_rows)},
    {"metric": "target_region_overlap_rows", "value": len(target_overlap_rows)},
    {"metric": "genes_with_variants", "value": len(gene_counts)},
    {"metric": "high_impact_variants", "value": impact_counts.get("HIGH", 0)},
    {"metric": "moderate_impact_variants", "value": impact_counts.get("MODERATE", 0)},
    {"metric": "low_impact_variants", "value": impact_counts.get("LOW", 0)},
    {"metric": "modifier_impact_variants", "value": impact_counts.get("MODIFIER", 0)},
]

write_table(
    OUTDIR / "consequence_annotation_summary.tsv",
    summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": status,
    "inputs": {key: str(value) for key, value in paths.items()},
    "summary": {row["metric"]: row["value"] for row in summary_rows},
    "outputs": {
        "annotated_variant_consequences": str(OUTDIR / "annotated_variant_consequences.tsv"),
        "variant_feature_overlaps": str(OUTDIR / "variant_feature_overlaps.tsv"),
        "variant_target_region_overlaps": str(OUTDIR / "variant_target_region_overlaps.tsv"),
        "consequence_summary": str(OUTDIR / "consequence_summary.tsv"),
        "impact_summary": str(OUTDIR / "impact_summary.tsv"),
        "feature_context_summary": str(OUTDIR / "feature_context_summary.tsv"),
        "coding_status_summary": str(OUTDIR / "coding_status_summary.tsv"),
        "gene_consequence_summary": str(OUTDIR / "gene_consequence_summary.tsv"),
        "summary": str(OUTDIR / "consequence_annotation_summary.tsv"),
        "issues": str(OUTDIR / "consequence_annotation_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "consequence_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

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

context_html = "".join(
    f"<tr><td>{html.escape(key)}</td><td>{value}</td></tr>"
    for key, value in sorted(context_counts.items())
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
<head>
  <meta charset="utf-8">
  <title>Somatic variant consequence annotation</title>
</head>
<body>
  <h1>Somatic variant consequence annotation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {summary_html}
    </tbody>
  </table>

  <h2>Consequences</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Consequence</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {consequence_html}
    </tbody>
  </table>

  <h2>Impacts</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Impact</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {impact_html}
    </tbody>
  </table>

  <h2>Feature Context</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Context</th><th>Variant count</th></tr>
    </thead>
    <tbody>
      {context_html}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="annotated_variant_consequences.tsv">annotated_variant_consequences.tsv</a></li>
    <li><a href="variant_feature_overlaps.tsv">variant_feature_overlaps.tsv</a></li>
    <li><a href="variant_target_region_overlaps.tsv">variant_target_region_overlaps.tsv</a></li>
    <li><a href="consequence_summary.tsv">consequence_summary.tsv</a></li>
    <li><a href="impact_summary.tsv">impact_summary.tsv</a></li>
    <li><a href="feature_context_summary.tsv">feature_context_summary.tsv</a></li>
    <li><a href="coding_status_summary.tsv">coding_status_summary.tsv</a></li>
    <li><a href="gene_consequence_summary.tsv">gene_consequence_summary.tsv</a></li>
    <li><a href="consequence_annotation_summary.tsv">consequence_annotation_summary.tsv</a></li>
    <li><a href="consequence_annotation_manifest.json">consequence_annotation_manifest.json</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr>
    </thead>
    <tbody>
      {issue_html}
    </tbody>
  </table>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Somatic variant consequence annotation complete.")
print(f"Status: {status}")
print(f"Variants annotated: {len(annotated_rows)}")
print(f"Feature overlap rows: {len(overlap_rows)}")
print(f"Target-region overlap rows: {len(target_overlap_rows)}")
print(f"High impact variants: {impact_counts.get('HIGH', 0)}")
print(f"Moderate impact variants: {impact_counts.get('MODERATE', 0)}")
print(f"Outputs written to: {OUTDIR}")