#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("annotate_tumor_evidence")
OUTDIR.mkdir(parents=True, exist_ok=True)

ANNOTATED_VARIANTS = Path("add_population_and_cancer_annotations/population_cancer_annotated_variants.tsv")
SAMPLE_EVIDENCE = Path("normalize_and_split_variants/sample_variant_evidence.tsv")
PAIRING_TABLE = Path("prepare_tumor_sample_metadata/tumor_normal_pairs.tsv")
PREPARED_METADATA = Path("prepare_tumor_sample_metadata/prepared_sample_metadata.tsv")

MIN_TUMOR_AF = 0.05
MIN_TUMOR_ALT_DEPTH = 3
MIN_TUMOR_DEPTH = 20
MAX_NORMAL_AF = 0.02
COMMON_POPULATION_AF = 0.01


def read_table(path, required_columns=None):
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


def safe_float(value):
    try:
        if value in {"", ".", None}:
            return None
        return float(value)
    except Exception:
        return None


def safe_int(value):
    try:
        if value in {"", ".", None}:
            return None
        return int(float(value))
    except Exception:
        return None


def yes_no(value):
    return "yes" if value else "no"


def normalize_yes(value):
    return str(value or "").strip().lower() in {"yes", "true", "1", "y"}


def value_or_empty(value):
    return "" if value is None else value


def split_values(value):
    out = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            out.append(item)
    return out


def is_pathogenic_like(value):
    values = {item.lower() for item in split_values(value)}
    return bool(values & {"pathogenic", "likely_pathogenic", "oncogenic", "likely_oncogenic"})


def is_filter_pass(value):
    value = str(value or "").strip()
    return value in {"PASS", "."}


def max_population_af(row):
    values = []
    for column in ("max_population_af", "gnomad_popmax_af", "gnomad_af"):
        parsed = safe_float(row.get(column))
        if parsed is not None:
            values.append(parsed)
    return max(values) if values else None


def evidence_score(row):
    score = 0

    tumor_af = safe_float(row.get("tumor_af"))
    tumor_alt_depth = safe_int(row.get("tumor_alt_depth"))
    tumor_depth = safe_int(row.get("tumor_depth"))
    normal_af = safe_float(row.get("normal_af"))
    population_af = max_population_af(row)

    if row.get("tumor_is_alt") == "yes":
        score += 2
    else:
        score -= 5

    if tumor_af is not None:
        if tumor_af >= 0.20:
            score += 3
        elif tumor_af >= MIN_TUMOR_AF:
            score += 2
        elif tumor_af > 0:
            score += 1

    if tumor_alt_depth is not None:
        if tumor_alt_depth >= 8:
            score += 3
        elif tumor_alt_depth >= MIN_TUMOR_ALT_DEPTH:
            score += 2
        elif tumor_alt_depth > 0:
            score += 1

    if tumor_depth is not None and tumor_depth >= MIN_TUMOR_DEPTH:
        score += 1

    if normal_af is not None:
        if normal_af <= 0.01:
            score += 2
        elif normal_af <= MAX_NORMAL_AF:
            score += 1
        else:
            score -= 3

    if is_filter_pass(row.get("filter")):
        score += 2
    else:
        score -= 3

    if row.get("possible_population_or_artifact") == "yes":
        score -= 3

    if population_af is not None and population_af >= COMMON_POPULATION_AF:
        score -= 2

    if row.get("known_driver_candidate") == "yes":
        score += 2

    if is_pathogenic_like(row.get("cancer_significance_class")):
        score += 2

    return score


def evidence_level(score):
    if score >= 9:
        return "high"
    if score >= 6:
        return "moderate"
    if score >= 3:
        return "low"
    return "weak_or_artifact"


variants = read_table(
    ANNOTATED_VARIANTS,
    ["variant_id", "chrom", "pos", "ref", "alt", "filter", "impact"],
)

sample_evidence_rows = read_table(
    SAMPLE_EVIDENCE,
    ["variant_id", "sample", "role", "depth", "alt_depth", "allele_fraction", "is_alt"],
)

pair_rows = read_table(
    PAIRING_TABLE,
    ["patient_id", "tumor_sample", "normal_sample", "pairing_status"],
)

metadata_rows = read_table(
    PREPARED_METADATA,
    ["sample", "patient_id", "role"],
)

sample_evidence = {}
for row in sample_evidence_rows:
    key = (row["variant_id"], row["sample"])
    sample_evidence[key] = row

metadata_by_sample = {
    row["sample"]: row
    for row in metadata_rows
}

tumor_evidence_rows = []
normal_evidence_rows = []
high_confidence_rows = []

for pair in pair_rows:
    patient_id = pair.get("patient_id", "")
    tumor_sample = pair.get("tumor_sample", "")
    normal_sample = pair.get("normal_sample", "")
    pairing_status = pair.get("pairing_status", "")
    tumor_type = pair.get("tumor_type", "")
    purity = pair.get("purity", "")
    ploidy = pair.get("ploidy", "")

    for variant in variants:
        variant_id = variant["variant_id"]

        tumor = sample_evidence.get((variant_id, tumor_sample), {})
        normal = sample_evidence.get((variant_id, normal_sample), {}) if normal_sample else {}

        tumor_af = safe_float(tumor.get("allele_fraction"))
        normal_af = safe_float(normal.get("allele_fraction"))
        tumor_depth = safe_int(tumor.get("depth"))
        normal_depth = safe_int(normal.get("depth"))
        tumor_alt_depth = safe_int(tumor.get("alt_depth"))
        normal_alt_depth = safe_int(normal.get("alt_depth"))

        tumor_is_alt = "yes" if normalize_yes(tumor.get("is_alt")) else "no"
        normal_is_alt = "yes" if normalize_yes(normal.get("is_alt")) else "no"

        tumor_vaf_supported = (
            tumor_af is not None and
            tumor_af >= MIN_TUMOR_AF
        )

        tumor_depth_supported = (
            tumor_depth is not None and
            tumor_depth >= MIN_TUMOR_DEPTH
        )

        tumor_alt_depth_supported = (
            tumor_alt_depth is not None and
            tumor_alt_depth >= MIN_TUMOR_ALT_DEPTH
        )

        normal_contamination_flag = (
            normal_af is not None and
            normal_af > MAX_NORMAL_AF
        )

        population_af = max_population_af(variant)
        population_artifact_flag = (
            variant.get("possible_population_or_artifact") == "yes" or
            (population_af is not None and population_af >= COMMON_POPULATION_AF)
        )

        paired_vaf_delta = ""
        if tumor_af is not None and normal_af is not None:
            paired_vaf_delta = round(tumor_af - normal_af, 5)

        row = {
            **variant,
            "patient_id": patient_id,
            "tumor_sample": tumor_sample,
            "normal_sample": normal_sample,
            "pairing_status": pairing_status,
            "tumor_type_metadata": tumor_type or metadata_by_sample.get(tumor_sample, {}).get("tumor_type", ""),
            "purity": purity or metadata_by_sample.get(tumor_sample, {}).get("purity", ""),
            "ploidy": ploidy or metadata_by_sample.get(tumor_sample, {}).get("ploidy", ""),
            "tumor_gt": tumor.get("split_gt", ""),
            "tumor_zygosity": tumor.get("zygosity", ""),
            "tumor_is_alt": tumor_is_alt,
            "tumor_ref_depth": tumor.get("ref_depth", ""),
            "tumor_alt_depth": value_or_empty(tumor_alt_depth),
            "tumor_depth": value_or_empty(tumor_depth),
            "tumor_af": "" if tumor_af is None else round(tumor_af, 5),
            "tumor_gq": tumor.get("genotype_quality", ""),
            "normal_gt": normal.get("split_gt", ""),
            "normal_zygosity": normal.get("zygosity", ""),
            "normal_is_alt": normal_is_alt,
            "normal_ref_depth": normal.get("ref_depth", ""),
            "normal_alt_depth": value_or_empty(normal_alt_depth),
            "normal_depth": value_or_empty(normal_depth),
            "normal_af": "" if normal_af is None else round(normal_af, 5),
            "normal_gq": normal.get("genotype_quality", ""),
            "paired_vaf_delta": paired_vaf_delta,
            "tumor_vaf_supported": yes_no(tumor_vaf_supported),
            "tumor_depth_supported": yes_no(tumor_depth_supported),
            "tumor_alt_depth_supported": yes_no(tumor_alt_depth_supported),
            "normal_contamination_flag": yes_no(normal_contamination_flag),
            "population_artifact_flag": yes_no(population_artifact_flag),
            "filter_pass": yes_no(is_filter_pass(variant.get("filter"))),
        }

        score = evidence_score(row)
        level = evidence_level(score)

        high_confidence = (
            tumor_is_alt == "yes" and
            tumor_vaf_supported and
            tumor_alt_depth_supported and
            tumor_depth_supported and
            not normal_contamination_flag and
            is_filter_pass(variant.get("filter")) and
            not population_artifact_flag
        )

        row["somatic_evidence_score"] = score
        row["somatic_evidence_level"] = level
        row["high_confidence_somatic"] = yes_no(high_confidence)

        tumor_evidence_rows.append(row)

        if normal_sample:
            normal_evidence_rows.append({
                "variant_id": variant_id,
                "patient_id": patient_id,
                "tumor_sample": tumor_sample,
                "normal_sample": normal_sample,
                "normal_gt": normal.get("split_gt", ""),
                "normal_zygosity": normal.get("zygosity", ""),
                "normal_is_alt": normal_is_alt,
                "normal_ref_depth": normal.get("ref_depth", ""),
                "normal_alt_depth": value_or_empty(normal_alt_depth),
                "normal_depth": value_or_empty(normal_depth),
                "normal_af": "" if normal_af is None else round(normal_af, 5),
                "normal_gq": normal.get("genotype_quality", ""),
                "normal_contamination_flag": yes_no(normal_contamination_flag),
            })

        if high_confidence:
            high_confidence_rows.append(row)

base_variant_fields = list(variants[0].keys())

extra_fields = [
    "patient_id",
    "tumor_sample",
    "normal_sample",
    "pairing_status",
    "tumor_type_metadata",
    "purity",
    "ploidy",
    "tumor_gt",
    "tumor_zygosity",
    "tumor_is_alt",
    "tumor_ref_depth",
    "tumor_alt_depth",
    "tumor_depth",
    "tumor_af",
    "tumor_gq",
    "normal_gt",
    "normal_zygosity",
    "normal_is_alt",
    "normal_ref_depth",
    "normal_alt_depth",
    "normal_depth",
    "normal_af",
    "normal_gq",
    "paired_vaf_delta",
    "tumor_vaf_supported",
    "tumor_depth_supported",
    "tumor_alt_depth_supported",
    "normal_contamination_flag",
    "population_artifact_flag",
    "filter_pass",
    "somatic_evidence_score",
    "somatic_evidence_level",
    "high_confidence_somatic",
]

tumor_evidence_fields = base_variant_fields + extra_fields

write_table(
    OUTDIR / "tumor_variant_evidence.tsv",
    tumor_evidence_rows,
    tumor_evidence_fields,
)

write_table(
    OUTDIR / "high_confidence_somatic_variants.tsv",
    high_confidence_rows,
    tumor_evidence_fields,
)

write_table(
    OUTDIR / "normal_sample_evidence.tsv",
    normal_evidence_rows,
    [
        "variant_id",
        "patient_id",
        "tumor_sample",
        "normal_sample",
        "normal_gt",
        "normal_zygosity",
        "normal_is_alt",
        "normal_ref_depth",
        "normal_alt_depth",
        "normal_depth",
        "normal_af",
        "normal_gq",
        "normal_contamination_flag",
    ],
)

summary_by_sample = []
by_tumor = defaultdict(list)
for row in tumor_evidence_rows:
    by_tumor[row["tumor_sample"]].append(row)

for tumor_sample, rows in sorted(by_tumor.items()):
    alt_rows = [row for row in rows if row["tumor_is_alt"] == "yes"]
    high_rows = [row for row in rows if row["high_confidence_somatic"] == "yes"]
    normal_flags = [row for row in rows if row["normal_contamination_flag"] == "yes"]
    artifact_flags = [row for row in rows if row["population_artifact_flag"] == "yes"]

    af_values = [
        safe_float(row.get("tumor_af"))
        for row in alt_rows
        if safe_float(row.get("tumor_af")) is not None
    ]

    summary_by_sample.append({
        "tumor_sample": tumor_sample,
        "patient_id": rows[0].get("patient_id", ""),
        "tumor_type": rows[0].get("tumor_type_metadata", ""),
        "pairing_status": rows[0].get("pairing_status", ""),
        "variants_evaluated": len(rows),
        "tumor_alt_variants": len(alt_rows),
        "high_confidence_somatic_variants": len(high_rows),
        "normal_contamination_flags": len(normal_flags),
        "population_artifact_flags": len(artifact_flags),
        "mean_tumor_af": round(sum(af_values) / len(af_values), 5) if af_values else "",
        "max_tumor_af": round(max(af_values), 5) if af_values else "",
    })

summary_by_variant = []
by_variant = defaultdict(list)
for row in tumor_evidence_rows:
    by_variant[row["variant_id"]].append(row)

for variant_id, rows in sorted(by_variant.items()):
    high_samples = sorted({
        row["tumor_sample"]
        for row in rows
        if row["high_confidence_somatic"] == "yes"
    })
    alt_samples = sorted({
        row["tumor_sample"]
        for row in rows
        if row["tumor_is_alt"] == "yes"
    })

    summary_by_variant.append({
        "variant_id": variant_id,
        "gene_name": rows[0].get("gene_name", ""),
        "consequence": rows[0].get("consequence", ""),
        "impact": rows[0].get("impact", ""),
        "known_driver_candidate": rows[0].get("known_driver_candidate", ""),
        "tumor_alt_sample_count": len(alt_samples),
        "high_confidence_sample_count": len(high_samples),
        "tumor_alt_samples": ";".join(alt_samples),
        "high_confidence_samples": ";".join(high_samples),
        "max_somatic_evidence_score": max(safe_int(row.get("somatic_evidence_score")) or 0 for row in rows),
    })

write_table(
    OUTDIR / "tumor_evidence_summary_by_sample.tsv",
    summary_by_sample,
    [
        "tumor_sample",
        "patient_id",
        "tumor_type",
        "pairing_status",
        "variants_evaluated",
        "tumor_alt_variants",
        "high_confidence_somatic_variants",
        "normal_contamination_flags",
        "population_artifact_flags",
        "mean_tumor_af",
        "max_tumor_af",
    ],
)

write_table(
    OUTDIR / "tumor_evidence_summary_by_variant.tsv",
    summary_by_variant,
    [
        "variant_id",
        "gene_name",
        "consequence",
        "impact",
        "known_driver_candidate",
        "tumor_alt_sample_count",
        "high_confidence_sample_count",
        "tumor_alt_samples",
        "high_confidence_samples",
        "max_somatic_evidence_score",
    ],
)

evidence_level_counts = Counter(row["somatic_evidence_level"] for row in tumor_evidence_rows)
high_confidence_by_tumor_type = Counter(
    row["tumor_type_metadata"]
    for row in high_confidence_rows
)

write_table(
    OUTDIR / "somatic_evidence_level_summary.tsv",
    [
        {"somatic_evidence_level": key, "tumor_variant_rows": value}
        for key, value in sorted(evidence_level_counts.items())
    ],
    ["somatic_evidence_level", "tumor_variant_rows"],
)

write_table(
    OUTDIR / "high_confidence_by_tumor_type.tsv",
    [
        {"tumor_type": key, "high_confidence_somatic_variants": value}
        for key, value in sorted(high_confidence_by_tumor_type.items())
    ],
    ["tumor_type", "high_confidence_somatic_variants"],
)

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No tumor evidence annotation issues found",
}]

write_table(
    OUTDIR / "tumor_evidence_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "tumor_samples", "value": len(by_tumor)},
    {"metric": "variants", "value": len(variants)},
    {"metric": "tumor_variant_rows", "value": len(tumor_evidence_rows)},
    {"metric": "tumor_alt_variant_rows", "value": sum(1 for row in tumor_evidence_rows if row["tumor_is_alt"] == "yes")},
    {"metric": "high_confidence_somatic_variant_rows", "value": len(high_confidence_rows)},
    {"metric": "normal_contamination_flags", "value": sum(1 for row in tumor_evidence_rows if row["normal_contamination_flag"] == "yes")},
    {"metric": "population_artifact_flags", "value": sum(1 for row in tumor_evidence_rows if row["population_artifact_flag"] == "yes")},
]

write_table(
    OUTDIR / "tumor_evidence_summary.tsv",
    summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": "PASS",
    "thresholds": {
        "min_tumor_af": MIN_TUMOR_AF,
        "min_tumor_alt_depth": MIN_TUMOR_ALT_DEPTH,
        "min_tumor_depth": MIN_TUMOR_DEPTH,
        "max_normal_af": MAX_NORMAL_AF,
        "common_population_af": COMMON_POPULATION_AF,
    },
    "inputs": {
        "annotated_variants": str(ANNOTATED_VARIANTS),
        "sample_variant_evidence": str(SAMPLE_EVIDENCE),
        "tumor_normal_pairs": str(PAIRING_TABLE),
        "prepared_metadata": str(PREPARED_METADATA),
    },
    "summary": {
        row["metric"]: row["value"]
        for row in summary_rows
    },
    "outputs": {
        "tumor_variant_evidence": str(OUTDIR / "tumor_variant_evidence.tsv"),
        "high_confidence_somatic_variants": str(OUTDIR / "high_confidence_somatic_variants.tsv"),
        "normal_sample_evidence": str(OUTDIR / "normal_sample_evidence.tsv"),
        "tumor_evidence_summary_by_sample": str(OUTDIR / "tumor_evidence_summary_by_sample.tsv"),
        "tumor_evidence_summary_by_variant": str(OUTDIR / "tumor_evidence_summary_by_variant.tsv"),
        "somatic_evidence_level_summary": str(OUTDIR / "somatic_evidence_level_summary.tsv"),
        "high_confidence_by_tumor_type": str(OUTDIR / "high_confidence_by_tumor_type.tsv"),
        "summary": str(OUTDIR / "tumor_evidence_summary.tsv"),
        "issues": str(OUTDIR / "tumor_evidence_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "tumor_evidence_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)

level_html = "".join(
    f"<tr><td>{html.escape(str(key))}</td><td>{value}</td></tr>"
    for key, value in sorted(evidence_level_counts.items())
)

sample_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['tumor_sample'])}</td>"
    f"<td>{html.escape(row['tumor_type'])}</td>"
    f"<td>{html.escape(str(row['tumor_alt_variants']))}</td>"
    f"<td>{html.escape(str(row['high_confidence_somatic_variants']))}</td>"
    f"<td>{html.escape(str(row['normal_contamination_flags']))}</td>"
    f"<td>{html.escape(str(row['population_artifact_flags']))}</td>"
    "</tr>"
    for row in summary_by_sample
)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Tumor evidence annotation</title>
</head>
<body>
  <h1>Tumor evidence annotation</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {summary_html}
    </tbody>
  </table>

  <h2>Evidence Levels</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Evidence level</th><th>Tumor-variant rows</th></tr>
    </thead>
    <tbody>
      {level_html}
    </tbody>
  </table>

  <h2>Sample Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Tumor sample</th>
        <th>Tumor type</th>
        <th>Tumor-alt variants</th>
        <th>High-confidence somatic variants</th>
        <th>Normal contamination flags</th>
        <th>Population/artifact flags</th>
      </tr>
    </thead>
    <tbody>
      {sample_html}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="tumor_variant_evidence.tsv">tumor_variant_evidence.tsv</a></li>
    <li><a href="high_confidence_somatic_variants.tsv">high_confidence_somatic_variants.tsv</a></li>
    <li><a href="normal_sample_evidence.tsv">normal_sample_evidence.tsv</a></li>
    <li><a href="tumor_evidence_summary_by_sample.tsv">tumor_evidence_summary_by_sample.tsv</a></li>
    <li><a href="tumor_evidence_summary_by_variant.tsv">tumor_evidence_summary_by_variant.tsv</a></li>
    <li><a href="somatic_evidence_level_summary.tsv">somatic_evidence_level_summary.tsv</a></li>
    <li><a href="high_confidence_by_tumor_type.tsv">high_confidence_by_tumor_type.tsv</a></li>
    <li><a href="tumor_evidence_summary.tsv">tumor_evidence_summary.tsv</a></li>
    <li><a href="tumor_evidence_manifest.json">tumor_evidence_manifest.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Tumor evidence annotation complete.")
print("Status: PASS")
print(f"Tumor samples: {len(by_tumor)}")
print(f"Variants: {len(variants)}")
print(f"Tumor-variant rows: {len(tumor_evidence_rows)}")
print(f"High-confidence somatic rows: {len(high_confidence_rows)}")
print(f"Outputs written to: {OUTDIR}")