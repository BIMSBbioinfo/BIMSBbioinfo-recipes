#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("somatic_variant_qc_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

NORMALIZED_VARIANTS_PATH = Path("normalize_and_split_variants/normalized_variants.tsv")
GENOTYPE_CALLS_PATH = Path("normalize_and_split_variants/genotype_calls.tsv")
TUMOR_EVIDENCE_PATH = Path("annotate_tumor_evidence/tumor_variant_evidence.tsv")
HIGH_CONFIDENCE_PATH = Path("annotate_tumor_evidence/high_confidence_somatic_variants.tsv")
TMB_PATH = Path("mutation_burden_and_spectrum_summary/tumor_mutation_burden.tsv")
TITV_PATH = Path("mutation_burden_and_spectrum_summary/titv_summary.tsv")
VARIANT_TYPE_BY_SAMPLE_PATH = Path("mutation_burden_and_spectrum_summary/variant_type_by_sample.tsv")

OVERVIEW_PATH = OUTDIR / "somatic_variant_qc_overview.tsv"
FILTER_SUMMARY_PATH = OUTDIR / "variant_filter_summary.tsv"
TYPE_SUMMARY_PATH = OUTDIR / "variant_type_summary.tsv"
IMPACT_SUMMARY_PATH = OUTDIR / "consequence_impact_summary.tsv"
SAMPLE_QC_PATH = OUTDIR / "sample_variant_qc_summary.tsv"
AF_DEPTH_SUMMARY_PATH = OUTDIR / "tumor_af_depth_summary.tsv"
POP_ARTIFACT_SUMMARY_PATH = OUTDIR / "population_artifact_summary.tsv"
HIGH_CONFIDENCE_SUMMARY_PATH = OUTDIR / "high_confidence_summary.tsv"
ISSUES_PATH = OUTDIR / "somatic_variant_qc_issues.csv"
MANIFEST_PATH = OUTDIR / "somatic_variant_qc_manifest.json"
REPORT_PATH = OUTDIR / "report.html"

SAMPLE_ALIASES = ["tumor_sample", "sample", "sample_id", "tumor"]
PATIENT_ALIASES = ["patient_id", "case_id", "patient", "case"]
TUMOR_TYPE_ALIASES = ["tumor_type", "cancer_type", "diagnosis"]
CHROM_ALIASES = ["chrom", "chromosome", "#CHROM", "CHROM", "contig"]
POS_ALIASES = ["pos", "position", "POS", "start"]
REF_ALIASES = ["ref", "REF", "reference_allele"]
ALT_ALIASES = ["alt", "ALT", "alternate_allele"]
FILTER_ALIASES = ["filter", "FILTER", "vcf_filter"]
GENE_ALIASES = ["gene", "gene_name", "symbol", "gene_id"]
CONSEQUENCE_ALIASES = ["consequence", "variant_consequence", "effect"]
IMPACT_ALIASES = ["impact", "variant_impact", "predicted_impact", "consequence_severity"]
TUMOR_AF_ALIASES = ["tumor_af", "tumor_vaf", "af", "variant_allele_fraction"]
NORMAL_AF_ALIASES = ["normal_af", "normal_vaf"]
TUMOR_DEPTH_ALIASES = ["tumor_depth", "tumor_dp", "dp"]
NORMAL_DEPTH_ALIASES = ["normal_depth", "normal_dp"]
TUMOR_ALT_DEPTH_ALIASES = ["tumor_alt_depth", "tumor_ad", "alt_depth"]
NORMAL_ALT_DEPTH_ALIASES = ["normal_alt_depth", "normal_ad"]
POP_AF_ALIASES = ["population_af", "max_population_af", "gnomad_af", "af_popmax"]
HIGH_CONF_ALIASES = ["high_confidence_somatic", "high_confidence", "is_high_confidence"]
ARTIFACT_ALIASES = ["possible_artifact", "artifact_flag", "normal_contamination_flag"]
EVIDENCE_LEVEL_ALIASES = ["evidence_level", "somatic_evidence_level"]
TARGET_ALIASES = ["target_region_overlap", "in_target_region", "targeted_region"]
DRIVER_ALIASES = ["known_driver_candidate", "driver_candidate", "known_cancer_variant"]
ACTIONABLE_ALIASES = ["actionable", "actionability", "actionability_level"]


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
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def pick(row, aliases, default=""):
    lower = {key.lower(): key for key in row.keys()}
    for alias in aliases:
        if alias in row and str(row[alias]).strip() != "":
            return str(row[alias]).strip()
        key = lower.get(alias.lower())
        if key is not None and str(row.get(key, "")).strip() != "":
            return str(row[key]).strip()
    return default


def to_float(value, default=None):
    try:
        if value in (None, ""):
            return default
        return float(str(value))
    except Exception:
        return default


def to_int(value, default=None):
    try:
        if value in (None, ""):
            return default
        return int(float(str(value)))
    except Exception:
        return default


def is_truthy(value):
    return str(value).strip().lower() in {
        "1",
        "yes",
        "true",
        "pass",
        "passed",
        "high",
        "high_confidence",
        "known",
        "matched",
    }


def variant_key(row):
    direct = pick(row, ["variant_id", "variant_key", "normalized_variant_id"])
    if direct:
        return direct

    chrom = pick(row, CHROM_ALIASES)
    pos = pick(row, POS_ALIASES)
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()
    return f"{chrom}:{pos}:{ref}>{alt}"


def classify_variant_type(row):
    existing = pick(row, ["variant_type", "type"])
    if existing:
        return existing.lower()

    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()

    if not ref or not alt:
        return "unknown"
    if alt.startswith("<") and alt.endswith(">"):
        return "symbolic"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    if len(ref) == len(alt):
        return "mnv"

    return "complex"


def is_pass_filter(row):
    value = pick(row, FILTER_ALIASES).lower()
    return value in {"", ".", "pass"}


def is_high_confidence(row):
    for alias in HIGH_CONF_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    evidence = pick(row, EVIDENCE_LEVEL_ALIASES).lower()
    return evidence in {"high", "strong", "pass", "high_confidence"}


def has_artifact_flag(row):
    for alias in ARTIFACT_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    tumor_af = to_float(pick(row, TUMOR_AF_ALIASES), 0.0)
    normal_af = to_float(pick(row, NORMAL_AF_ALIASES), 0.0)

    if tumor_af is not None and normal_af is not None:
        if normal_af >= 0.05 and normal_af >= tumor_af * 0.5:
            return True

    return False


def is_common_population(row):
    values = []
    for alias in POP_AF_ALIASES:
        value = to_float(pick(row, [alias]))
        if value is not None:
            values.append(value)

    if not values:
        return False

    return max(values) >= 0.01


def is_actionable(row):
    for alias in ACTIONABLE_ALIASES:
        value = pick(row, [alias]).strip().lower()
        if value and value not in {"na", "none", "unknown", ".", "no", "false", "not_actionable"}:
            return True
    return False


def is_driver(row):
    for alias in DRIVER_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True
    return False


def numeric_summary(values):
    values = sorted(v for v in values if v is not None and math.isfinite(v))

    if not values:
        return {
            "count": 0,
            "min": "NA",
            "q1": "NA",
            "median": "NA",
            "mean": "NA",
            "q3": "NA",
            "max": "NA",
        }

    def quantile(q):
        if len(values) == 1:
            return values[0]
        pos = (len(values) - 1) * q
        low = math.floor(pos)
        high = math.ceil(pos)
        if low == high:
            return values[low]
        return values[low] * (high - pos) + values[high] * (pos - low)

    return {
        "count": len(values),
        "min": f"{values[0]:.6g}",
        "q1": f"{quantile(0.25):.6g}",
        "median": f"{quantile(0.50):.6g}",
        "mean": f"{(sum(values) / len(values)):.6g}",
        "q3": f"{quantile(0.75):.6g}",
        "max": f"{values[-1]:.6g}",
    }


def deduplicate_sample_variants(rows):
    seen = set()
    deduped = []

    for row in rows:
        sample = pick(row, SAMPLE_ALIASES)
        key = variant_key(row)

        if not sample:
            continue

        item = (sample, key)
        if item in seen:
            continue

        seen.add(item)
        deduped.append(row)

    return deduped


def transition_status(row):
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()

    if len(ref) != 1 or len(alt) != 1:
        return ""

    if {ref, alt} in ({"A", "G"}, {"C", "T"}):
        return "transition"

    if ref in "ACGT" and alt in "ACGT":
        return "transversion"

    return ""


issues = []

normalized_rows = read_tsv(NORMALIZED_VARIANTS_PATH)
genotype_rows = read_tsv(GENOTYPE_CALLS_PATH)
evidence_rows = read_tsv(TUMOR_EVIDENCE_PATH)
high_confidence_rows = read_tsv(HIGH_CONFIDENCE_PATH)
tmb_rows = read_tsv(TMB_PATH)
titv_rows = read_tsv(TITV_PATH)
variant_type_by_sample_rows = read_tsv(VARIANT_TYPE_BY_SAMPLE_PATH)

if not evidence_rows:
    issues.append({
        "level": "ERROR",
        "source": "Annotate Tumor Evidence",
        "item": str(TUMOR_EVIDENCE_PATH),
        "message": "Tumor evidence table is missing or empty",
    })
    write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])
    raise SystemExit("Somatic variant QC summary failed. See " + str(ISSUES_PATH))

if not normalized_rows:
    issues.append({
        "level": "WARNING",
        "source": "Normalize and Split Variants",
        "item": str(NORMALIZED_VARIANTS_PATH),
        "message": "Normalized variant table is missing or empty; QC will use tumor evidence rows only",
    })

if not high_confidence_rows:
    issues.append({
        "level": "WARNING",
        "source": "Annotate Tumor Evidence",
        "item": str(HIGH_CONFIDENCE_PATH),
        "message": "High-confidence somatic variant table is missing or empty",
    })

if not tmb_rows:
    issues.append({
        "level": "WARNING",
        "source": "Mutation Burden and Spectrum Summary",
        "item": str(TMB_PATH),
        "message": "Mutation burden table is missing or empty",
    })

evidence_rows = deduplicate_sample_variants(evidence_rows)

sample_rows = defaultdict(list)
for row in evidence_rows:
    sample_rows[pick(row, SAMPLE_ALIASES)].append(row)

unique_variant_keys = {variant_key(row) for row in normalized_rows} if normalized_rows else {variant_key(row) for row in evidence_rows}
high_conf_keys = {(pick(row, SAMPLE_ALIASES), variant_key(row)) for row in high_confidence_rows}

filter_counts = Counter()
for row in evidence_rows:
    value = pick(row, FILTER_ALIASES, "NA")
    if value in {"", "."}:
        value = "PASS"
    filter_counts[value] += 1

filter_rows = [
    {
        "filter": key,
        "sample_variant_count": count,
        "fraction": f"{count / len(evidence_rows):.6f}" if evidence_rows else "0",
    }
    for key, count in sorted(filter_counts.items())
]

write_tsv(FILTER_SUMMARY_PATH, filter_rows, ["filter", "sample_variant_count", "fraction"])

type_counts = Counter(classify_variant_type(row) for row in evidence_rows)
type_rows = [
    {
        "variant_type": key,
        "sample_variant_count": count,
        "fraction": f"{count / len(evidence_rows):.6f}" if evidence_rows else "0",
    }
    for key, count in sorted(type_counts.items())
]

write_tsv(TYPE_SUMMARY_PATH, type_rows, ["variant_type", "sample_variant_count", "fraction"])

impact_counts = Counter()
consequence_counts = Counter()

for row in evidence_rows:
    impact = pick(row, IMPACT_ALIASES, "NA")
    consequence = pick(row, CONSEQUENCE_ALIASES, "NA")
    impact_counts[impact or "NA"] += 1
    consequence_counts[consequence or "NA"] += 1

impact_rows = []
for key, count in sorted(impact_counts.items()):
    impact_rows.append({
        "summary_type": "impact",
        "label": key,
        "sample_variant_count": count,
        "fraction": f"{count / len(evidence_rows):.6f}" if evidence_rows else "0",
    })

for key, count in sorted(consequence_counts.items()):
    impact_rows.append({
        "summary_type": "consequence",
        "label": key,
        "sample_variant_count": count,
        "fraction": f"{count / len(evidence_rows):.6f}" if evidence_rows else "0",
    })

write_tsv(IMPACT_SUMMARY_PATH, impact_rows, ["summary_type", "label", "sample_variant_count", "fraction"])

sample_qc_rows = []

for sample in sorted(sample_rows):
    rows = sample_rows[sample]
    patient_id = pick(rows[0], PATIENT_ALIASES)
    tumor_type = pick(rows[0], TUMOR_TYPE_ALIASES)

    tumor_af_values = [to_float(pick(row, TUMOR_AF_ALIASES)) for row in rows]
    normal_af_values = [to_float(pick(row, NORMAL_AF_ALIASES)) for row in rows]
    tumor_depth_values = [to_float(pick(row, TUMOR_DEPTH_ALIASES)) for row in rows]
    tumor_alt_depth_values = [to_float(pick(row, TUMOR_ALT_DEPTH_ALIASES)) for row in rows]

    snv_rows = [row for row in rows if classify_variant_type(row) == "snv"]
    transitions = sum(transition_status(row) == "transition" for row in snv_rows)
    transversions = sum(transition_status(row) == "transversion" for row in snv_rows)

    if transversions > 0:
        titv_ratio = f"{transitions / transversions:.6f}"
    else:
        titv_ratio = "NA"

    sample_qc_rows.append({
        "tumor_sample": sample,
        "patient_id": patient_id,
        "tumor_type": tumor_type,
        "sample_variant_rows": len(rows),
        "unique_variants": len({variant_key(row) for row in rows}),
        "pass_filter_variants": sum(is_pass_filter(row) for row in rows),
        "high_confidence_variants": sum(is_high_confidence(row) for row in rows),
        "possible_artifact_variants": sum(has_artifact_flag(row) for row in rows),
        "common_population_variants": sum(is_common_population(row) for row in rows),
        "driver_candidate_variants": sum(is_driver(row) for row in rows),
        "actionable_variants": sum(is_actionable(row) for row in rows),
        "snvs": sum(classify_variant_type(row) == "snv" for row in rows),
        "indels": sum(classify_variant_type(row) in {"insertion", "deletion"} for row in rows),
        "transitions": transitions,
        "transversions": transversions,
        "titv_ratio": titv_ratio,
        "median_tumor_af": numeric_summary(tumor_af_values)["median"],
        "median_normal_af": numeric_summary(normal_af_values)["median"],
        "median_tumor_depth": numeric_summary(tumor_depth_values)["median"],
        "median_tumor_alt_depth": numeric_summary(tumor_alt_depth_values)["median"],
    })

write_tsv(
    SAMPLE_QC_PATH,
    sample_qc_rows,
    [
        "tumor_sample",
        "patient_id",
        "tumor_type",
        "sample_variant_rows",
        "unique_variants",
        "pass_filter_variants",
        "high_confidence_variants",
        "possible_artifact_variants",
        "common_population_variants",
        "driver_candidate_variants",
        "actionable_variants",
        "snvs",
        "indels",
        "transitions",
        "transversions",
        "titv_ratio",
        "median_tumor_af",
        "median_normal_af",
        "median_tumor_depth",
        "median_tumor_alt_depth",
    ],
)

af_depth_rows = []
metrics = [
    ("tumor_af", [to_float(pick(row, TUMOR_AF_ALIASES)) for row in evidence_rows]),
    ("normal_af", [to_float(pick(row, NORMAL_AF_ALIASES)) for row in evidence_rows]),
    ("tumor_depth", [to_float(pick(row, TUMOR_DEPTH_ALIASES)) for row in evidence_rows]),
    ("normal_depth", [to_float(pick(row, NORMAL_DEPTH_ALIASES)) for row in evidence_rows]),
    ("tumor_alt_depth", [to_float(pick(row, TUMOR_ALT_DEPTH_ALIASES)) for row in evidence_rows]),
    ("normal_alt_depth", [to_float(pick(row, NORMAL_ALT_DEPTH_ALIASES)) for row in evidence_rows]),
]

for metric, values in metrics:
    summary = numeric_summary(values)
    af_depth_rows.append({
        "metric": metric,
        **summary,
    })

write_tsv(AF_DEPTH_SUMMARY_PATH, af_depth_rows, ["metric", "count", "min", "q1", "median", "mean", "q3", "max"])

pop_artifact_rows = [
    {
        "metric": "possible_artifact_or_normal_support_variants",
        "value": sum(has_artifact_flag(row) for row in evidence_rows),
    },
    {
        "metric": "common_population_frequency_variants",
        "value": sum(is_common_population(row) for row in evidence_rows),
    },
    {
        "metric": "low_tumor_af_lt_0_05_variants",
        "value": sum((to_float(pick(row, TUMOR_AF_ALIASES), 0.0) or 0.0) < 0.05 for row in evidence_rows),
    },
    {
        "metric": "low_tumor_alt_depth_lt_3_variants",
        "value": sum((to_int(pick(row, TUMOR_ALT_DEPTH_ALIASES), 0) or 0) < 3 for row in evidence_rows),
    },
    {
        "metric": "normal_af_ge_0_02_variants",
        "value": sum((to_float(pick(row, NORMAL_AF_ALIASES), 0.0) or 0.0) >= 0.02 for row in evidence_rows),
    },
]

write_tsv(POP_ARTIFACT_SUMMARY_PATH, pop_artifact_rows, ["metric", "value"])

high_confidence_summary_rows = [
    {
        "metric": "tumor_evidence_rows",
        "value": len(evidence_rows),
    },
    {
        "metric": "high_confidence_table_rows",
        "value": len(high_confidence_rows),
    },
    {
        "metric": "high_confidence_by_flag",
        "value": sum(is_high_confidence(row) for row in evidence_rows),
    },
    {
        "metric": "non_high_confidence_by_flag",
        "value": sum(not is_high_confidence(row) for row in evidence_rows),
    },
    {
        "metric": "pass_filter_high_confidence",
        "value": sum(is_pass_filter(row) and is_high_confidence(row) for row in evidence_rows),
    },
    {
        "metric": "high_confidence_with_artifact_flag",
        "value": sum(is_high_confidence(row) and has_artifact_flag(row) for row in evidence_rows),
    },
]

write_tsv(HIGH_CONFIDENCE_SUMMARY_PATH, high_confidence_summary_rows, ["metric", "value"])

status = "PASS"
if any(row["level"] == "WARNING" for row in issues):
    status = "WARNING"

overview_rows = [
    {"metric": "status", "value": status},
    {"metric": "normalized_unique_variants", "value": len(unique_variant_keys)},
    {"metric": "genotype_call_rows", "value": len(genotype_rows)},
    {"metric": "tumor_evidence_sample_variant_rows", "value": len(evidence_rows)},
    {"metric": "tumor_samples", "value": len(sample_rows)},
    {"metric": "high_confidence_somatic_rows", "value": len(high_confidence_rows)},
    {"metric": "pass_filter_sample_variants", "value": sum(is_pass_filter(row) for row in evidence_rows)},
    {"metric": "non_pass_filter_sample_variants", "value": sum(not is_pass_filter(row) for row in evidence_rows)},
    {"metric": "snv_sample_variants", "value": type_counts["snv"]},
    {"metric": "indel_sample_variants", "value": type_counts["insertion"] + type_counts["deletion"]},
    {"metric": "possible_artifact_variants", "value": sum(has_artifact_flag(row) for row in evidence_rows)},
    {"metric": "common_population_frequency_variants", "value": sum(is_common_population(row) for row in evidence_rows)},
    {"metric": "mutation_burden_samples", "value": len(tmb_rows)},
    {"metric": "titv_summary_samples", "value": len(titv_rows)},
    {"metric": "variant_type_by_sample_rows", "value": len(variant_type_by_sample_rows)},
]

write_tsv(OVERVIEW_PATH, overview_rows, ["metric", "value"])
write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])

manifest = {
    "status": status,
    "inputs": {
        "normalized_variants": str(NORMALIZED_VARIANTS_PATH),
        "genotype_calls": str(GENOTYPE_CALLS_PATH),
        "tumor_variant_evidence": str(TUMOR_EVIDENCE_PATH),
        "high_confidence_somatic_variants": str(HIGH_CONFIDENCE_PATH),
        "tumor_mutation_burden": str(TMB_PATH),
        "titv_summary": str(TITV_PATH),
        "variant_type_by_sample": str(VARIANT_TYPE_BY_SAMPLE_PATH),
    },
    "outputs": {
        "overview": str(OVERVIEW_PATH),
        "variant_filter_summary": str(FILTER_SUMMARY_PATH),
        "variant_type_summary": str(TYPE_SUMMARY_PATH),
        "consequence_impact_summary": str(IMPACT_SUMMARY_PATH),
        "sample_variant_qc_summary": str(SAMPLE_QC_PATH),
        "tumor_af_depth_summary": str(AF_DEPTH_SUMMARY_PATH),
        "population_artifact_summary": str(POP_ARTIFACT_SUMMARY_PATH),
        "high_confidence_summary": str(HIGH_CONFIDENCE_SUMMARY_PATH),
        "issues": str(ISSUES_PATH),
        "report": str(REPORT_PATH),
    },
}

MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

sample_html_rows = []
for row in sample_qc_rows:
    sample_html_rows.append(
        "<tr>"
        f"<td>{html.escape(row['tumor_sample'])}</td>"
        f"<td>{html.escape(row['tumor_type'])}</td>"
        f"<td>{html.escape(str(row['unique_variants']))}</td>"
        f"<td>{html.escape(str(row['high_confidence_variants']))}</td>"
        f"<td>{html.escape(str(row['possible_artifact_variants']))}</td>"
        f"<td>{html.escape(str(row['driver_candidate_variants']))}</td>"
        f"<td>{html.escape(str(row['actionable_variants']))}</td>"
        f"<td>{html.escape(str(row['titv_ratio']))}</td>"
        f"<td>{html.escape(str(row['median_tumor_af']))}</td>"
        "</tr>"
    )

filter_html_rows = []
for row in filter_rows:
    filter_html_rows.append(
        "<tr>"
        f"<td>{html.escape(row['filter'])}</td>"
        f"<td>{html.escape(str(row['sample_variant_count']))}</td>"
        f"<td>{html.escape(str(row['fraction']))}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Somatic variant QC summary</title>
</head>
<body>
  <h1>Somatic variant QC summary</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Overview</h2>
  <ul>
    <li>Tumor samples: <code>{len(sample_rows)}</code></li>
    <li>Evidence rows: <code>{len(evidence_rows)}</code></li>
    <li>High-confidence somatic rows: <code>{len(high_confidence_rows)}</code></li>
    <li>Possible artifact variants: <code>{sum(has_artifact_flag(row) for row in evidence_rows)}</code></li>
    <li>Common population-frequency variants: <code>{sum(is_common_population(row) for row in evidence_rows)}</code></li>
  </ul>

  <h2>Sample QC</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Tumor sample</th>
        <th>Tumor type</th>
        <th>Unique variants</th>
        <th>High-confidence</th>
        <th>Artifact flags</th>
        <th>Driver candidates</th>
        <th>Actionable</th>
        <th>Ti/Tv</th>
        <th>Median tumor AF</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_html_rows)}
    </tbody>
  </table>

  <h2>VCF filter summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Filter</th>
        <th>Sample-variant count</th>
        <th>Fraction</th>
      </tr>
    </thead>
    <tbody>
      {''.join(filter_html_rows)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="somatic_variant_qc_overview.tsv">somatic_variant_qc_overview.tsv</a></li>
    <li><a href="variant_filter_summary.tsv">variant_filter_summary.tsv</a></li>
    <li><a href="variant_type_summary.tsv">variant_type_summary.tsv</a></li>
    <li><a href="consequence_impact_summary.tsv">consequence_impact_summary.tsv</a></li>
    <li><a href="sample_variant_qc_summary.tsv">sample_variant_qc_summary.tsv</a></li>
    <li><a href="tumor_af_depth_summary.tsv">tumor_af_depth_summary.tsv</a></li>
    <li><a href="population_artifact_summary.tsv">population_artifact_summary.tsv</a></li>
    <li><a href="high_confidence_summary.tsv">high_confidence_summary.tsv</a></li>
    <li><a href="somatic_variant_qc_issues.csv">somatic_variant_qc_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT_PATH.write_text(report_html, encoding="utf-8")

print("Somatic variant QC summary complete.")
print(f"Status: {status}")
print(f"Tumor samples: {len(sample_rows)}")
print(f"Evidence rows: {len(evidence_rows)}")
print(f"Outputs written to: {OUTDIR}")