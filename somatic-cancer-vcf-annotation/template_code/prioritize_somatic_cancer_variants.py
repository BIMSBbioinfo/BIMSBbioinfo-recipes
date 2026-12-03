#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("prioritize_somatic_cancer_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

EVIDENCE_PATH = Path("annotate_tumor_evidence/tumor_variant_evidence.tsv")
HIGH_CONFIDENCE_PATH = Path("annotate_tumor_evidence/high_confidence_somatic_variants.tsv")
TMB_PATH = Path("mutation_burden_and_spectrum_summary/tumor_mutation_burden.tsv")

PRIORITIZED_PATH = OUTDIR / "prioritized_somatic_variants.tsv"
TOP_PATH = OUTDIR / "top_somatic_candidate_variants.tsv"
ACTIONABLE_PATH = OUTDIR / "actionable_somatic_variants.tsv"
TIER_SUMMARY_PATH = OUTDIR / "priority_tier_summary.tsv"
SAMPLE_SUMMARY_PATH = OUTDIR / "priority_summary_by_sample.tsv"
GENE_SUMMARY_PATH = OUTDIR / "priority_summary_by_gene.tsv"
SUMMARY_PATH = OUTDIR / "somatic_variant_prioritization_summary.tsv"
ISSUES_PATH = OUTDIR / "somatic_variant_prioritization_issues.csv"
MANIFEST_PATH = OUTDIR / "somatic_variant_prioritization_manifest.json"
REPORT_PATH = OUTDIR / "report.html"

SAMPLE_ALIASES = ["tumor_sample", "sample", "sample_id", "tumor"]
PATIENT_ALIASES = ["patient_id", "case_id", "patient", "case"]
TUMOR_TYPE_ALIASES = ["tumor_type", "cancer_type", "diagnosis"]
NORMAL_SAMPLE_ALIASES = ["normal_sample", "normal"]
CHROM_ALIASES = ["chrom", "chromosome", "#CHROM", "CHROM", "contig"]
POS_ALIASES = ["pos", "position", "POS", "start"]
REF_ALIASES = ["ref", "REF", "reference_allele"]
ALT_ALIASES = ["alt", "ALT", "alternate_allele"]
FILTER_ALIASES = ["filter", "FILTER", "vcf_filter"]
GENE_ALIASES = ["gene_name", "gene", "symbol", "gene_id"]
GENE_ID_ALIASES = ["gene_id", "ensembl_gene_id"]
CONSEQUENCE_ALIASES = ["consequence", "variant_consequence", "effect"]
IMPACT_ALIASES = ["impact", "variant_impact", "predicted_impact"]
TUMOR_AF_ALIASES = ["tumor_af", "tumor_vaf", "af", "variant_allele_fraction"]
NORMAL_AF_ALIASES = ["normal_af", "normal_vaf"]
TUMOR_DEPTH_ALIASES = ["tumor_depth", "tumor_dp", "dp"]
NORMAL_DEPTH_ALIASES = ["normal_depth", "normal_dp"]
TUMOR_ALT_DEPTH_ALIASES = ["tumor_alt_depth", "tumor_ad", "alt_depth"]
NORMAL_ALT_DEPTH_ALIASES = ["normal_alt_depth", "normal_ad"]
POP_AF_ALIASES = ["population_af", "max_population_af", "gnomad_af", "af_popmax"]
CANCER_ROLE_ALIASES = ["cancer_gene_role", "role", "oncogene_tsg"]
CLINICAL_ALIASES = ["clinical_significance", "cancer_clinical_significance", "significance"]
ACTIONABILITY_ALIASES = ["actionability", "actionability_level", "therapeutic_context", "drug", "therapy"]
CANCER_VARIANT_ALIASES = ["known_cancer_variant", "cancer_variant_match", "matched_cancer_variant"]
DRIVER_ALIASES = ["known_driver_candidate", "driver_candidate", "driver"]
EVIDENCE_LEVEL_ALIASES = ["evidence_level", "somatic_evidence_level"]
HIGH_CONF_ALIASES = ["high_confidence_somatic", "high_confidence", "is_high_confidence"]
ARTIFACT_ALIASES = ["possible_artifact", "artifact_flag", "normal_contamination_flag"]
TARGET_ALIASES = ["target_region_overlap", "in_target_region", "targeted_region"]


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


def sanitize_text(value):
    value = str(value or "").strip()
    return value if value else "NA"


def variant_key(row):
    direct = pick(row, ["variant_id", "variant_key", "normalized_variant_id"])
    if direct:
        return direct

    chrom = pick(row, CHROM_ALIASES)
    pos = pick(row, POS_ALIASES)
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()
    return f"{chrom}:{pos}:{ref}>{alt}"


def classify_variant_type(ref, alt):
    ref = (ref or "").upper()
    alt = (alt or "").upper()

    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    if len(ref) == len(alt):
        return "mnv"
    return "complex"


def consequence_severity(row):
    impact = pick(row, IMPACT_ALIASES).lower()
    consequence = pick(row, CONSEQUENCE_ALIASES).lower()

    high_terms = [
        "frameshift",
        "stop_gained",
        "stop_lost",
        "start_lost",
        "splice_acceptor",
        "splice_donor",
        "nonsense",
    ]

    moderate_terms = [
        "missense",
        "protein_altering",
        "inframe_insertion",
        "inframe_deletion",
        "coding_sequence",
    ]

    low_terms = [
        "synonymous",
        "utr",
        "intron",
        "intergenic",
        "upstream",
        "downstream",
    ]

    if impact == "high" or any(term in consequence for term in high_terms):
        return "high"
    if impact == "moderate" or any(term in consequence for term in moderate_terms):
        return "moderate"
    if impact == "low" or any(term in consequence for term in low_terms):
        return "low"

    return "modifier"


def is_high_confidence(row):
    for alias in HIGH_CONF_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    evidence_level = pick(row, EVIDENCE_LEVEL_ALIASES).lower()
    return evidence_level in {"high", "strong", "pass", "high_confidence"}


def is_pass_filter(row):
    value = pick(row, FILTER_ALIASES).lower()
    return value in {"", ".", "pass"}


def population_af(row):
    values = []
    for alias in POP_AF_ALIASES:
        value = to_float(pick(row, [alias]))
        if value is not None:
            values.append(value)
    return max(values) if values else None


def has_cancer_gene_role(row):
    role = pick(row, CANCER_ROLE_ALIASES).lower()
    if not role:
        return False
    return role not in {"na", "none", "unknown", ".", "not_available"}


def has_known_cancer_variant(row):
    for alias in CANCER_VARIANT_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    clinical = pick(row, CLINICAL_ALIASES).lower()
    if clinical and clinical not in {"na", "none", "unknown", ".", "not_available"}:
        return True

    return False


def has_driver_annotation(row):
    for alias in DRIVER_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    return has_cancer_gene_role(row) or has_known_cancer_variant(row)


def has_actionability(row):
    for alias in ACTIONABILITY_ALIASES:
        value = pick(row, [alias]).strip().lower()
        if value and value not in {
            "na",
            "none",
            "unknown",
            ".",
            "not_available",
            "not_actionable",
            "no",
            "false",
        }:
            return True
    return False


def has_artifact_flag(row):
    for alias in ARTIFACT_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    normal_af = to_float(pick(row, NORMAL_AF_ALIASES), 0.0)
    tumor_af = to_float(pick(row, TUMOR_AF_ALIASES), 0.0)

    if normal_af is not None and tumor_af is not None:
        if normal_af >= 0.05 and normal_af >= tumor_af * 0.5:
            return True

    return False


def targeted(row):
    value = pick(row, TARGET_ALIASES).lower()
    if not value:
        return ""
    return "yes" if is_truthy(value) or value in {"overlap", "target", "targeted"} else "no"


def score_variant(row):
    score = 0
    reasons = []
    cautions = []

    high_conf = is_high_confidence(row)
    pass_filter = is_pass_filter(row)
    severity = consequence_severity(row)
    tumor_af = to_float(pick(row, TUMOR_AF_ALIASES), 0.0)
    normal_af = to_float(pick(row, NORMAL_AF_ALIASES), 0.0)
    tumor_depth = to_int(pick(row, TUMOR_DEPTH_ALIASES), 0)
    tumor_alt_depth = to_int(pick(row, TUMOR_ALT_DEPTH_ALIASES), 0)
    pop_af = population_af(row)

    if high_conf:
        score += 25
        reasons.append("high_confidence_somatic")
    else:
        cautions.append("not_high_confidence")

    if pass_filter:
        score += 8
        reasons.append("vcf_filter_pass")
    else:
        cautions.append("non_pass_filter")

    if tumor_af >= 0.30:
        score += 12
        reasons.append("high_tumor_vaf")
    elif tumor_af >= 0.10:
        score += 8
        reasons.append("moderate_tumor_vaf")
    elif tumor_af >= 0.05:
        score += 4
        reasons.append("low_but_detectable_tumor_vaf")
    else:
        cautions.append("very_low_tumor_vaf")

    if tumor_alt_depth >= 10:
        score += 8
        reasons.append("strong_alt_read_support")
    elif tumor_alt_depth >= 5:
        score += 5
        reasons.append("moderate_alt_read_support")
    elif tumor_alt_depth >= 3:
        score += 2
        reasons.append("minimal_alt_read_support")
    else:
        cautions.append("low_alt_read_support")

    if tumor_depth >= 50:
        score += 5
        reasons.append("good_tumor_depth")
    elif tumor_depth >= 20:
        score += 3
        reasons.append("acceptable_tumor_depth")
    else:
        cautions.append("low_tumor_depth")

    if normal_af <= 0.01:
        score += 8
        reasons.append("absent_or_low_in_normal")
    elif normal_af <= 0.03:
        score += 3
        reasons.append("low_normal_vaf")
    else:
        score -= 15
        cautions.append("normal_sample_support")

    if severity == "high":
        score += 25
        reasons.append("high_impact_consequence")
    elif severity == "moderate":
        score += 15
        reasons.append("moderate_impact_consequence")
    elif severity == "low":
        score += 3
        reasons.append("low_impact_consequence")
    else:
        cautions.append("modifier_or_unclear_consequence")

    if has_cancer_gene_role(row):
        score += 18
        reasons.append("cancer_gene")

    if has_known_cancer_variant(row):
        score += 22
        reasons.append("known_cancer_variant")

    if has_driver_annotation(row):
        score += 12
        reasons.append("driver_candidate_annotation")

    if has_actionability(row):
        score += 20
        reasons.append("actionability_annotation")

    clinical = pick(row, CLINICAL_ALIASES).lower()
    if "pathogenic" in clinical or "oncogenic" in clinical:
        score += 12
        reasons.append("pathogenic_or_oncogenic_annotation")

    if pop_af is not None:
        if pop_af >= 0.01:
            score -= 25
            cautions.append("common_population_frequency")
        elif pop_af >= 0.001:
            score -= 8
            cautions.append("detectable_population_frequency")
        else:
            score += 5
            reasons.append("rare_or_absent_population_frequency")

    if has_artifact_flag(row):
        score -= 20
        cautions.append("possible_artifact_or_normal_contamination")

    if score < 0:
        score = 0

    tier = assign_tier(score, high_conf, severity, row, cautions)

    return {
        "priority_score": int(round(score)),
        "priority_tier": tier,
        "priority_reasons": ";".join(dict.fromkeys(reasons)),
        "caution_flags": ";".join(dict.fromkeys(cautions)),
    }


def assign_tier(score, high_conf, severity, row, cautions):
    actionable = has_actionability(row)
    known_cancer = has_known_cancer_variant(row)
    cancer_gene = has_cancer_gene_role(row)
    driver = has_driver_annotation(row)

    has_major_caution = any(flag in cautions for flag in [
        "common_population_frequency",
        "possible_artifact_or_normal_contamination",
        "not_high_confidence",
    ])

    if (
        score >= 85
        and high_conf
        and not has_major_caution
        and (actionable or known_cancer)
        and severity in {"high", "moderate"}
    ):
        return "tier_1_actionable_or_known_driver"

    if (
        score >= 65
        and high_conf
        and not has_major_caution
        and (driver or cancer_gene or severity in {"high", "moderate"})
    ):
        return "tier_2_likely_relevant"

    if score >= 45 and high_conf and not has_major_caution:
        return "tier_3_candidate"

    return "tier_4_low_priority_or_review"


def tier_rank(tier):
    order = {
        "tier_1_actionable_or_known_driver": 1,
        "tier_2_likely_relevant": 2,
        "tier_3_candidate": 3,
        "tier_4_low_priority_or_review": 4,
    }
    return order.get(tier, 9)


def deduplicate(rows):
    seen = set()
    result = []

    for row in rows:
        sample = pick(row, SAMPLE_ALIASES)
        key = (sample, variant_key(row))

        if key in seen:
            continue

        seen.add(key)
        result.append(row)

    return result


issues = []

evidence_rows = read_tsv(EVIDENCE_PATH)
high_confidence_rows = read_tsv(HIGH_CONFIDENCE_PATH)

if not evidence_rows:
    issues.append({
        "level": "ERROR",
        "source": "Annotate Tumor Evidence",
        "item": str(EVIDENCE_PATH),
        "message": "Tumor evidence table is missing or empty",
    })

if issues:
    write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])
    raise SystemExit("Somatic variant prioritization failed. See " + str(ISSUES_PATH))

source_rows = high_confidence_rows if high_confidence_rows else evidence_rows
source_rows = deduplicate(source_rows)

if not high_confidence_rows:
    issues.append({
        "level": "WARNING",
        "source": "Annotate Tumor Evidence",
        "item": str(HIGH_CONFIDENCE_PATH),
        "message": "High-confidence table missing or empty; prioritizing all tumor evidence rows",
    })

tmb_rows = {
    pick(row, SAMPLE_ALIASES): row
    for row in read_tsv(TMB_PATH)
    if pick(row, SAMPLE_ALIASES)
}

prioritized_rows = []

for row in source_rows:
    sample = pick(row, SAMPLE_ALIASES)
    gene = pick(row, GENE_ALIASES)
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()
    score_info = score_variant(row)

    tmb = ""
    if sample in tmb_rows:
        tmb = pick(tmb_rows[sample], ["tmb_variants_per_mb"])

    prioritized = {
        "tumor_sample": sample,
        "patient_id": pick(row, PATIENT_ALIASES),
        "normal_sample": pick(row, NORMAL_SAMPLE_ALIASES),
        "tumor_type": pick(row, TUMOR_TYPE_ALIASES),
        "variant_id": variant_key(row),
        "chrom": pick(row, CHROM_ALIASES),
        "pos": pick(row, POS_ALIASES),
        "ref": ref,
        "alt": alt,
        "variant_type": classify_variant_type(ref, alt),
        "gene_id": pick(row, GENE_ID_ALIASES),
        "gene": gene,
        "consequence": pick(row, CONSEQUENCE_ALIASES),
        "impact": pick(row, IMPACT_ALIASES),
        "consequence_severity": consequence_severity(row),
        "filter": pick(row, FILTER_ALIASES),
        "tumor_depth": pick(row, TUMOR_DEPTH_ALIASES),
        "tumor_alt_depth": pick(row, TUMOR_ALT_DEPTH_ALIASES),
        "tumor_af": pick(row, TUMOR_AF_ALIASES),
        "normal_depth": pick(row, NORMAL_DEPTH_ALIASES),
        "normal_alt_depth": pick(row, NORMAL_ALT_DEPTH_ALIASES),
        "normal_af": pick(row, NORMAL_AF_ALIASES),
        "population_af": "" if population_af(row) is None else population_af(row),
        "cancer_gene_role": pick(row, CANCER_ROLE_ALIASES),
        "clinical_significance": pick(row, CLINICAL_ALIASES),
        "actionability": pick(row, ACTIONABILITY_ALIASES),
        "known_cancer_variant": "yes" if has_known_cancer_variant(row) else "no",
        "known_driver_candidate": "yes" if has_driver_annotation(row) else "no",
        "actionable": "yes" if has_actionability(row) else "no",
        "high_confidence_somatic": "yes" if is_high_confidence(row) else "no",
        "target_region_overlap": targeted(row),
        "sample_tmb_variants_per_mb": tmb,
        **score_info,
    }

    prioritized_rows.append(prioritized)

prioritized_rows.sort(
    key=lambda row: (
        row["tumor_sample"],
        tier_rank(row["priority_tier"]),
        -int(row["priority_score"]),
        row["gene"],
        row["variant_id"],
    )
)

priority_fields = [
    "tumor_sample",
    "patient_id",
    "normal_sample",
    "tumor_type",
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "gene_id",
    "gene",
    "consequence",
    "impact",
    "consequence_severity",
    "filter",
    "tumor_depth",
    "tumor_alt_depth",
    "tumor_af",
    "normal_depth",
    "normal_alt_depth",
    "normal_af",
    "population_af",
    "cancer_gene_role",
    "clinical_significance",
    "actionability",
    "known_cancer_variant",
    "known_driver_candidate",
    "actionable",
    "high_confidence_somatic",
    "target_region_overlap",
    "sample_tmb_variants_per_mb",
    "priority_score",
    "priority_tier",
    "priority_reasons",
    "caution_flags",
]

write_tsv(PRIORITIZED_PATH, prioritized_rows, priority_fields)

top_rows = [
    row for row in prioritized_rows
    if row["priority_tier"] != "tier_4_low_priority_or_review"
]

if not top_rows:
    top_rows = prioritized_rows[:25]
else:
    top_rows = top_rows[:50]

write_tsv(TOP_PATH, top_rows, priority_fields)

actionable_rows = [
    row for row in prioritized_rows
    if row["actionable"] == "yes" or row["priority_tier"] == "tier_1_actionable_or_known_driver"
]

write_tsv(ACTIONABLE_PATH, actionable_rows, priority_fields)

tier_counts = Counter(row["priority_tier"] for row in prioritized_rows)
tier_rows = []
for tier in sorted(tier_counts, key=tier_rank):
    tier_rows.append({
        "priority_tier": tier,
        "variant_count": tier_counts[tier],
    })

write_tsv(TIER_SUMMARY_PATH, tier_rows, ["priority_tier", "variant_count"])

sample_summary = []
by_sample = defaultdict(list)

for row in prioritized_rows:
    by_sample[row["tumor_sample"]].append(row)

for sample in sorted(by_sample):
    rows = by_sample[sample]
    sample_summary.append({
        "tumor_sample": sample,
        "patient_id": rows[0]["patient_id"],
        "tumor_type": rows[0]["tumor_type"],
        "prioritized_variants": len(rows),
        "tier_1_variants": sum(row["priority_tier"] == "tier_1_actionable_or_known_driver" for row in rows),
        "tier_2_variants": sum(row["priority_tier"] == "tier_2_likely_relevant" for row in rows),
        "tier_3_variants": sum(row["priority_tier"] == "tier_3_candidate" for row in rows),
        "actionable_variants": sum(row["actionable"] == "yes" for row in rows),
        "known_driver_candidate_variants": sum(row["known_driver_candidate"] == "yes" for row in rows),
        "top_priority_score": max(int(row["priority_score"]) for row in rows) if rows else 0,
    })

write_tsv(
    SAMPLE_SUMMARY_PATH,
    sample_summary,
    [
        "tumor_sample",
        "patient_id",
        "tumor_type",
        "prioritized_variants",
        "tier_1_variants",
        "tier_2_variants",
        "tier_3_variants",
        "actionable_variants",
        "known_driver_candidate_variants",
        "top_priority_score",
    ],
)

gene_summary = []
by_gene = defaultdict(list)

for row in prioritized_rows:
    gene = row["gene"] or row["gene_id"] or "NA"
    by_gene[gene].append(row)

for gene, rows in sorted(
    by_gene.items(),
    key=lambda item: (-max(int(row["priority_score"]) for row in item[1]), item[0])
):
    samples = sorted({row["tumor_sample"] for row in rows})
    gene_summary.append({
        "gene": gene,
        "variant_count": len(rows),
        "tumor_sample_count": len(samples),
        "tumor_samples": ";".join(samples),
        "best_priority_tier": sorted({row["priority_tier"] for row in rows}, key=tier_rank)[0],
        "best_priority_score": max(int(row["priority_score"]) for row in rows),
        "actionable_variants": sum(row["actionable"] == "yes" for row in rows),
        "known_driver_candidate_variants": sum(row["known_driver_candidate"] == "yes" for row in rows),
    })

write_tsv(
    GENE_SUMMARY_PATH,
    gene_summary,
    [
        "gene",
        "variant_count",
        "tumor_sample_count",
        "tumor_samples",
        "best_priority_tier",
        "best_priority_score",
        "actionable_variants",
        "known_driver_candidate_variants",
    ],
)

status = "PASS"
if any(row["level"] == "WARNING" for row in issues):
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "input_evidence_rows", "value": len(evidence_rows)},
    {"metric": "high_confidence_input_rows", "value": len(high_confidence_rows)},
    {"metric": "prioritized_variants", "value": len(prioritized_rows)},
    {"metric": "top_candidate_variants", "value": len(top_rows)},
    {"metric": "actionable_variants", "value": len(actionable_rows)},
    {"metric": "tier_1_variants", "value": tier_counts["tier_1_actionable_or_known_driver"]},
    {"metric": "tier_2_variants", "value": tier_counts["tier_2_likely_relevant"]},
    {"metric": "tier_3_variants", "value": tier_counts["tier_3_candidate"]},
    {"metric": "tier_4_variants", "value": tier_counts["tier_4_low_priority_or_review"]},
    {"metric": "tumor_samples", "value": len(by_sample)},
    {"metric": "genes_with_prioritized_variants", "value": len(by_gene)},
]

write_tsv(SUMMARY_PATH, summary_rows, ["metric", "value"])
write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])

manifest = {
    "status": status,
    "inputs": {
        "tumor_variant_evidence": str(EVIDENCE_PATH),
        "high_confidence_somatic_variants": str(HIGH_CONFIDENCE_PATH),
        "tumor_mutation_burden": str(TMB_PATH),
    },
    "outputs": {
        "prioritized_somatic_variants": str(PRIORITIZED_PATH),
        "top_somatic_candidate_variants": str(TOP_PATH),
        "actionable_somatic_variants": str(ACTIONABLE_PATH),
        "priority_tier_summary": str(TIER_SUMMARY_PATH),
        "priority_summary_by_sample": str(SAMPLE_SUMMARY_PATH),
        "priority_summary_by_gene": str(GENE_SUMMARY_PATH),
        "summary": str(SUMMARY_PATH),
        "issues": str(ISSUES_PATH),
        "report": str(REPORT_PATH),
    },
}

MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

top_html_rows = []
for row in top_rows[:20]:
    top_html_rows.append(
        "<tr>"
        f"<td>{html.escape(row['tumor_sample'])}</td>"
        f"<td>{html.escape(row['gene'])}</td>"
        f"<td>{html.escape(row['variant_id'])}</td>"
        f"<td>{html.escape(row['consequence'])}</td>"
        f"<td>{html.escape(row['priority_tier'])}</td>"
        f"<td>{html.escape(str(row['priority_score']))}</td>"
        f"<td>{html.escape(row['actionable'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Somatic cancer variant prioritization</title>
</head>
<body>
  <h1>Somatic cancer variant prioritization</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Prioritized variants: <code>{len(prioritized_rows)}</code></li>
    <li>Top candidate variants: <code>{len(top_rows)}</code></li>
    <li>Actionable variants: <code>{len(actionable_rows)}</code></li>
    <li>Samples: <code>{len(by_sample)}</code></li>
    <li>Genes: <code>{len(by_gene)}</code></li>
  </ul>

  <h2>Top candidates</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Tumor sample</th>
        <th>Gene</th>
        <th>Variant</th>
        <th>Consequence</th>
        <th>Tier</th>
        <th>Score</th>
        <th>Actionable</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_html_rows)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="prioritized_somatic_variants.tsv">prioritized_somatic_variants.tsv</a></li>
    <li><a href="top_somatic_candidate_variants.tsv">top_somatic_candidate_variants.tsv</a></li>
    <li><a href="actionable_somatic_variants.tsv">actionable_somatic_variants.tsv</a></li>
    <li><a href="priority_tier_summary.tsv">priority_tier_summary.tsv</a></li>
    <li><a href="priority_summary_by_sample.tsv">priority_summary_by_sample.tsv</a></li>
    <li><a href="priority_summary_by_gene.tsv">priority_summary_by_gene.tsv</a></li>
    <li><a href="somatic_variant_prioritization_summary.tsv">somatic_variant_prioritization_summary.tsv</a></li>
    <li><a href="somatic_variant_prioritization_issues.csv">somatic_variant_prioritization_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT_PATH.write_text(report_html, encoding="utf-8")

print("Somatic cancer variant prioritization complete.")
print(f"Status: {status}")
print(f"Prioritized variants: {len(prioritized_rows)}")
print(f"Top candidate variants: {len(top_rows)}")
print(f"Actionable variants: {len(actionable_rows)}")
print(f"Outputs written to: {OUTDIR}")