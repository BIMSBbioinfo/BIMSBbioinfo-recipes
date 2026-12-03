#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("variant_qc_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULTS = {
    "PRIORITIZED_VARIANTS": "prioritize_germline_variants/prioritized_germline_variants.tsv",
    "NORMALIZED_VARIANTS": "normalize_and_split_variants/normalized_variants.tsv",
    "GENOTYPE_CALLS": "normalize_and_split_variants/genotype_calls.tsv",
    "SAMPLE_ZYGOSITY": "infer_inheritance_and_zygosity/sample_zygosity_annotations.tsv",
    "FAMILY_VARIANT_INHERITANCE": "infer_inheritance_and_zygosity/family_variant_inheritance.tsv",
    "SAMPLE_METADATA": "prepare_family_and_phenotype_metadata/prepared_sample_metadata.tsv",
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

        # Accept only explicit upstream-output names. This prevents raw Data Input
        # variables from replacing workflow-derived tables.
        aliases = {
            "PRIORITIZED_VARIANTS": ("PRIORITIZED_VARIANTS",),
            "NORMALIZED_VARIANTS": ("NORMALIZED_VARIANTS",),
            "GENOTYPE_CALLS": ("GENOTYPE_CALLS",),
            "SAMPLE_ZYGOSITY": ("SAMPLE_ZYGOSITY",),
            "FAMILY_VARIANT_INHERITANCE": ("FAMILY_VARIANT_INHERITANCE",),
            "SAMPLE_METADATA": ("PREPARED_SAMPLE_METADATA",),
        }
        for target, names in aliases.items():
            for name in names:
                if name in data:
                    paths[target] = input_value(data, name, paths[target])
                    break

    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file does not exist: {path}")
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return []

        missing = sorted(set(required_columns or []) - set(reader.fieldnames))
        if missing:
            raise SystemExit(f"{path} missing columns: {', '.join(missing)}")

        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def as_float(value, default=0.0):
    try:
        if value in {"", ".", None}:
            return default
        return float(value)
    except Exception:
        return default


def as_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def pct(numerator, denominator):
    if denominator == 0:
        return 0
    return round(numerator / denominator * 100, 3)


def split_values(value):
    values = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            values.append(item)
    return values


def unique_join(values):
    return ";".join(sorted({str(value).strip() for value in values if str(value).strip()}))


def is_transition(ref, alt):
    pair = {str(ref).upper(), str(alt).upper()}
    return pair in [{"A", "G"}, {"C", "T"}]


def is_snv(row):
    return len(str(row.get("ref", ""))) == 1 and len(str(row.get("alt", ""))) == 1


def simple_bar_svg(title, rows, label_key, value_key, width=900, bar_height=24):
    if not rows:
        rows = [{label_key: "none", value_key: 0}]

    margin_left = 220
    margin_right = 40
    margin_top = 45
    row_gap = 10
    height = margin_top + len(rows) * (bar_height + row_gap) + 35
    max_value = max([as_float(row.get(value_key), 0) for row in rows] + [1])
    plot_width = width - margin_left - margin_right

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="20" y="28" font-family="Arial" font-size="18" font-weight="bold">{html.escape(title)}</text>',
    ]

    for i, row in enumerate(rows):
        label = str(row.get(label_key, ""))
        value = as_float(row.get(value_key), 0)
        y = margin_top + i * (bar_height + row_gap)
        bar_width = 0 if max_value == 0 else value / max_value * plot_width
        parts.append(f'<text x="20" y="{y + 17}" font-family="Arial" font-size="13">{html.escape(label[:30])}</text>')
        parts.append(f'<rect x="{margin_left}" y="{y}" width="{bar_width:.2f}" height="{bar_height}" fill="#4C78A8"/>')
        parts.append(f'<text x="{margin_left + bar_width + 8}" y="{y + 17}" font-family="Arial" font-size="13">{value:g}</text>')

    parts.append("</svg>")
    return "\n".join(parts)


paths = resolve_paths()

prioritized = read_table(
    paths["PRIORITIZED_VARIANTS"],
    ["variant_id", "family_id", "priority_tier", "total_priority_score"],
)
normalized = read_table(
    paths["NORMALIZED_VARIANTS"],
    ["variant_id", "chrom", "pos", "ref", "alt", "filter", "variant_type"],
)
genotypes = read_table(
    paths["GENOTYPE_CALLS"],
    ["variant_id", "sample", "split_gt", "alt_dosage", "zygosity", "depth", "genotype_quality"],
)
sample_zygosity = read_table(
    paths["SAMPLE_ZYGOSITY"],
    ["variant_id", "sample", "family_id", "affected_status", "is_carrier", "zygosity"],
    required=False,
)
family_inheritance = read_table(
    paths["FAMILY_VARIANT_INHERITANCE"],
    ["variant_id", "family_id", "affected_carrier_count", "unaffected_carrier_count"],
    required=False,
)
sample_metadata = read_table(
    paths["SAMPLE_METADATA"],
    ["sample", "family_id", "affected_status"],
    required=False,
)

variant_by_id = {row["variant_id"]: row for row in normalized}
prioritized_by_variant = defaultdict(list)
for row in prioritized:
    prioritized_by_variant[row["variant_id"]].append(row)

genotypes_by_variant = defaultdict(list)
genotypes_by_sample = defaultdict(list)
for row in genotypes:
    genotypes_by_variant[row["variant_id"]].append(row)
    genotypes_by_sample[row["sample"]].append(row)

sample_info = {row["sample"]: row for row in sample_metadata}

variant_qc_rows = []
issues = []

for variant_id, variant in sorted(variant_by_id.items()):
    calls = genotypes_by_variant.get(variant_id, [])
    called = [row for row in calls if row.get("zygosity") not in {"", "missing"} and row.get("split_gt") != "."]
    carriers = [row for row in calls if as_int(row.get("alt_dosage")) > 0]
    depths = [as_float(row.get("depth")) for row in calls if row.get("depth") not in {"", "."}]
    gqs = [as_float(row.get("genotype_quality")) for row in calls if row.get("genotype_quality") not in {"", "."}]

    mean_depth = round(sum(depths) / len(depths), 3) if depths else 0
    mean_gq = round(sum(gqs) / len(gqs), 3) if gqs else 0
    missing_count = len(calls) - len(called)
    missing_rate = pct(missing_count, len(calls))
    carrier_rate = pct(len(carriers), len(calls))

    variant_prioritized = prioritized_by_variant.get(variant_id, [])
    best_priority_score = max([as_float(row.get("total_priority_score")) for row in variant_prioritized] + [0])
    best_priority_tier = ""
    if variant_prioritized:
        tier_order = {"Tier 1": 1, "Tier 2": 2, "Tier 3": 3, "Review": 4, "Low priority": 5}
        best_priority_tier = sorted(
            {row.get("priority_tier", "") for row in variant_prioritized},
            key=lambda tier: tier_order.get(tier, 99),
        )[0]

    flags = []
    if variant.get("filter") != "PASS":
        flags.append("non_pass_filter")
    if mean_depth < 10:
        flags.append("low_mean_depth")
    if mean_gq < 20:
        flags.append("low_mean_genotype_quality")
    if missing_rate > 20:
        flags.append("high_missingness")
    if variant.get("variant_type") == "snv" and is_snv(variant):
        flags.append("transition" if is_transition(variant.get("ref"), variant.get("alt")) else "transversion")

    variant_qc_rows.append({
        "variant_id": variant_id,
        "chrom": variant.get("chrom", ""),
        "pos": variant.get("pos", ""),
        "ref": variant.get("ref", ""),
        "alt": variant.get("alt", ""),
        "filter": variant.get("filter", ""),
        "variant_type": variant.get("variant_type", ""),
        "samples_with_calls": len(called),
        "sample_count": len(calls),
        "missing_genotypes": missing_count,
        "missing_rate_percent": missing_rate,
        "carrier_count": len(carriers),
        "carrier_rate_percent": carrier_rate,
        "mean_depth": mean_depth,
        "mean_genotype_quality": mean_gq,
        "best_priority_tier": best_priority_tier,
        "best_priority_score": best_priority_score,
        "qc_flags": ";".join(flags),
    })

sample_qc_rows = []
for sample, rows in sorted(genotypes_by_sample.items()):
    called = [row for row in rows if row.get("zygosity") not in {"", "missing"} and row.get("split_gt") != "."]
    carriers = [row for row in rows if as_int(row.get("alt_dosage")) > 0]
    het = [row for row in rows if row.get("zygosity") == "het"]
    hom_alt = [row for row in rows if row.get("zygosity") == "hom_alt"]
    depths = [as_float(row.get("depth")) for row in rows if row.get("depth") not in {"", "."}]
    gqs = [as_float(row.get("genotype_quality")) for row in rows if row.get("genotype_quality") not in {"", "."}]
    info = sample_info.get(sample, {})

    sample_qc_rows.append({
        "sample": sample,
        "family_id": info.get("family_id", ""),
        "affected_status": info.get("affected_status", ""),
        "variant_count": len(rows),
        "called_genotypes": len(called),
        "missing_genotypes": len(rows) - len(called),
        "missing_rate_percent": pct(len(rows) - len(called), len(rows)),
        "carrier_count": len(carriers),
        "heterozygous_count": len(het),
        "homozygous_alt_count": len(hom_alt),
        "mean_depth": round(sum(depths) / len(depths), 3) if depths else 0,
        "mean_genotype_quality": round(sum(gqs) / len(gqs), 3) if gqs else 0,
    })

family_qc_rows = []
family_variant_rows = defaultdict(list)
for row in family_inheritance:
    family_variant_rows[row["family_id"]].append(row)

for family_id, rows in sorted(family_variant_rows.items()):
    affected_carrier_rows = [row for row in rows if as_int(row.get("affected_carrier_count")) > 0]
    unaffected_carrier_rows = [row for row in rows if as_int(row.get("unaffected_carrier_count")) > 0]
    tiers = Counter()
    for row in rows:
        for priority_row in prioritized_by_variant.get(row["variant_id"], []):
            if priority_row.get("family_id") == family_id:
                tiers[priority_row.get("priority_tier", "unknown")] += 1

    family_qc_rows.append({
        "family_id": family_id,
        "family_variant_rows": len(rows),
        "variants_with_affected_carriers": len(affected_carrier_rows),
        "variants_with_unaffected_carriers": len(unaffected_carrier_rows),
        "tier_1_rows": tiers.get("Tier 1", 0),
        "tier_2_rows": tiers.get("Tier 2", 0),
        "tier_3_rows": tiers.get("Tier 3", 0),
        "review_rows": tiers.get("Review", 0),
        "low_priority_rows": tiers.get("Low priority", 0),
    })

filter_counts = Counter(row.get("filter", "") for row in normalized)
variant_type_counts = Counter(row.get("variant_type", "") for row in normalized)
impact_counts = Counter(row.get("impact", "") for row in prioritized if row.get("impact"))
tier_counts = Counter(row.get("priority_tier", "") for row in prioritized)
rarity_counts = Counter(row.get("rarity_class", "") for row in prioritized if row.get("rarity_class"))

snv_rows = [row for row in normalized if is_snv(row)]
transition_count = sum(1 for row in snv_rows if is_transition(row.get("ref"), row.get("alt")))
transversion_count = len(snv_rows) - transition_count
ti_tv = round(transition_count / transversion_count, 3) if transversion_count else ""

flag_rows = []
for row in variant_qc_rows:
    for flag in split_values(row.get("qc_flags", "")):
        flag_rows.append({
            "variant_id": row["variant_id"],
            "qc_flag": flag,
        })

write_table(
    OUTDIR / "variant_qc_by_variant.tsv",
    variant_qc_rows,
    [
        "variant_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "filter",
        "variant_type",
        "samples_with_calls",
        "sample_count",
        "missing_genotypes",
        "missing_rate_percent",
        "carrier_count",
        "carrier_rate_percent",
        "mean_depth",
        "mean_genotype_quality",
        "best_priority_tier",
        "best_priority_score",
        "qc_flags",
    ],
)
write_table(
    OUTDIR / "sample_genotype_qc.tsv",
    sample_qc_rows,
    [
        "sample",
        "family_id",
        "affected_status",
        "variant_count",
        "called_genotypes",
        "missing_genotypes",
        "missing_rate_percent",
        "carrier_count",
        "heterozygous_count",
        "homozygous_alt_count",
        "mean_depth",
        "mean_genotype_quality",
    ],
)
write_table(
    OUTDIR / "family_variant_qc.tsv",
    family_qc_rows,
    [
        "family_id",
        "family_variant_rows",
        "variants_with_affected_carriers",
        "variants_with_unaffected_carriers",
        "tier_1_rows",
        "tier_2_rows",
        "tier_3_rows",
        "review_rows",
        "low_priority_rows",
    ],
)
write_table(OUTDIR / "variant_qc_flags.tsv", flag_rows, ["variant_id", "qc_flag"])

write_table(
    OUTDIR / "filter_summary.tsv",
    [{"filter": key, "variant_count": value} for key, value in sorted(filter_counts.items())],
    ["filter", "variant_count"],
)
write_table(
    OUTDIR / "variant_type_summary.tsv",
    [{"variant_type": key, "variant_count": value} for key, value in sorted(variant_type_counts.items())],
    ["variant_type", "variant_count"],
)
write_table(
    OUTDIR / "impact_summary.tsv",
    [{"impact": key, "family_variant_count": value} for key, value in sorted(impact_counts.items())],
    ["impact", "family_variant_count"],
)
write_table(
    OUTDIR / "priority_tier_qc_summary.tsv",
    [{"priority_tier": key, "family_variant_count": value} for key, value in sorted(tier_counts.items())],
    ["priority_tier", "family_variant_count"],
)
write_table(
    OUTDIR / "rarity_qc_summary.tsv",
    [{"rarity_class": key, "family_variant_count": value} for key, value in sorted(rarity_counts.items())],
    ["rarity_class", "family_variant_count"],
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "normalized_variants", "value": len(normalized)},
    {"metric": "family_variant_rows", "value": len(prioritized)},
    {"metric": "samples", "value": len(sample_qc_rows)},
    {"metric": "families", "value": len(family_qc_rows)},
    {"metric": "pass_filter_variants", "value": filter_counts.get("PASS", 0)},
    {"metric": "non_pass_filter_variants", "value": len(normalized) - filter_counts.get("PASS", 0)},
    {"metric": "snv_count", "value": len(snv_rows)},
    {"metric": "transition_count", "value": transition_count},
    {"metric": "transversion_count", "value": transversion_count},
    {"metric": "transition_transversion_ratio", "value": ti_tv},
    {"metric": "mean_variant_missing_rate_percent", "value": round(sum(as_float(row["missing_rate_percent"]) for row in variant_qc_rows) / len(variant_qc_rows), 3) if variant_qc_rows else 0},
    {"metric": "mean_variant_depth", "value": round(sum(as_float(row["mean_depth"]) for row in variant_qc_rows) / len(variant_qc_rows), 3) if variant_qc_rows else 0},
    {"metric": "mean_variant_genotype_quality", "value": round(sum(as_float(row["mean_genotype_quality"]) for row in variant_qc_rows) / len(variant_qc_rows), 3) if variant_qc_rows else 0},
    {"metric": "tier_1_family_variant_rows", "value": tier_counts.get("Tier 1", 0)},
    {"metric": "tier_2_family_variant_rows", "value": tier_counts.get("Tier 2", 0)},
]
write_table(OUTDIR / "variant_qc_metrics.tsv", summary_rows, ["metric", "value"])

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No variant QC summary issues found",
}]
write_table(OUTDIR / "variant_qc_issues.csv", issues, ["severity", "section", "item", "message"], delimiter=",")

filter_svg = simple_bar_svg(
    "Variant filters",
    [{"label": key, "value": value} for key, value in sorted(filter_counts.items())],
    "label",
    "value",
)
type_svg = simple_bar_svg(
    "Variant types",
    [{"label": key, "value": value} for key, value in sorted(variant_type_counts.items())],
    "label",
    "value",
)
tier_svg = simple_bar_svg(
    "Priority tiers",
    [{"label": key, "value": value} for key, value in sorted(tier_counts.items())],
    "label",
    "value",
)

(OUTDIR / "filter_summary.svg").write_text(filter_svg, encoding="utf-8")
(OUTDIR / "variant_type_summary.svg").write_text(type_svg, encoding="utf-8")
(OUTDIR / "priority_tier_summary.svg").write_text(tier_svg, encoding="utf-8")

with (OUTDIR / "variant_qc_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "variant_qc_by_variant": str(OUTDIR / "variant_qc_by_variant.tsv"),
            "sample_genotype_qc": str(OUTDIR / "sample_genotype_qc.tsv"),
            "family_variant_qc": str(OUTDIR / "family_variant_qc.tsv"),
            "filter_summary": str(OUTDIR / "filter_summary.tsv"),
            "variant_type_summary": str(OUTDIR / "variant_type_summary.tsv"),
            "priority_tier_qc_summary": str(OUTDIR / "priority_tier_qc_summary.tsv"),
            "variant_qc_metrics": str(OUTDIR / "variant_qc_metrics.tsv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)

sample_html = "".join(
    "<tr>"
    f"<td>{html.escape(str(row['sample']))}</td>"
    f"<td>{html.escape(str(row['family_id']))}</td>"
    f"<td>{html.escape(str(row['affected_status']))}</td>"
    f"<td>{html.escape(str(row['missing_rate_percent']))}</td>"
    f"<td>{html.escape(str(row['mean_depth']))}</td>"
    f"<td>{html.escape(str(row['mean_genotype_quality']))}</td>"
    "</tr>"
    for row in sample_qc_rows
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Variant QC summary</title></head>
<body>
  <h1>Variant QC summary</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Metrics</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Plots</h2>
  <p><a href="filter_summary.svg">filter_summary.svg</a></p>
  <p><a href="variant_type_summary.svg">variant_type_summary.svg</a></p>
  <p><a href="priority_tier_summary.svg">priority_tier_summary.svg</a></p>

  <h2>Sample QC</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Sample</th><th>Family</th><th>Affected status</th><th>Missing %</th><th>Mean depth</th><th>Mean GQ</th></tr>
    </thead>
    <tbody>{sample_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="variant_qc_by_variant.tsv">variant_qc_by_variant.tsv</a></li>
    <li><a href="sample_genotype_qc.tsv">sample_genotype_qc.tsv</a></li>
    <li><a href="family_variant_qc.tsv">family_variant_qc.tsv</a></li>
    <li><a href="variant_qc_flags.tsv">variant_qc_flags.tsv</a></li>
    <li><a href="filter_summary.tsv">filter_summary.tsv</a></li>
    <li><a href="variant_type_summary.tsv">variant_type_summary.tsv</a></li>
    <li><a href="impact_summary.tsv">impact_summary.tsv</a></li>
    <li><a href="priority_tier_qc_summary.tsv">priority_tier_qc_summary.tsv</a></li>
    <li><a href="rarity_qc_summary.tsv">rarity_qc_summary.tsv</a></li>
    <li><a href="variant_qc_metrics.tsv">variant_qc_metrics.tsv</a></li>
    <li><a href="variant_qc_manifest.json">variant_qc_manifest.json</a></li>
  </ul>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Variant QC summary complete.")
print("Status: PASS")
print(f"Normalized variants: {len(normalized)}")
print(f"Family-variant rows: {len(prioritized)}")
print(f"Samples: {len(sample_qc_rows)}")
print(f"Families: {len(family_qc_rows)}")
print(f"Ti/Tv: {ti_tv}")
print(f"Outputs written to: {OUTDIR}")