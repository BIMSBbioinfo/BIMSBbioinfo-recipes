#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("structural_variant_qc_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

NORMALIZED_INPUT = Path("normalize_and_classify_svs/normalized_structural_variants.tsv")
SAMPLE_EVIDENCE_INPUT = Path("normalize_and_classify_svs/structural_variant_sample_evidence.tsv")
EFFECT_INPUT = Path("infer_dosage_and_fusion_effects/sv_effect_inference.tsv")
PER_SAMPLE_BURDEN_INPUT = Path("sv_burden_and_class_summary/per_sample_sv_burden.tsv")
BURDEN_SUMMARY_INPUT = Path("sv_burden_and_class_summary/burden_summary.tsv")

VARIANT_FLAGS_OUT = OUTDIR / "variant_quality_flags.tsv"
SAMPLE_QC_OUT = OUTDIR / "sample_qc_summary.tsv"
SVTYPE_QC_OUT = OUTDIR / "svtype_qc_summary.tsv"
FILTER_QC_OUT = OUTDIR / "filter_status_summary.tsv"
SUPPORT_QC_OUT = OUTDIR / "support_distribution_summary.tsv"
EFFECT_QC_OUT = OUTDIR / "effect_confidence_qc_summary.tsv"
QC_SUMMARY_OUT = OUTDIR / "structural_variant_qc_summary.tsv"
ISSUES_OUT = OUTDIR / "structural_variant_qc_issues.csv"
MANIFEST_OUT = OUTDIR / "structural_variant_qc_manifest.json"
REPORT_OUT = OUTDIR / "report.html"


issues = []


def add_issue(severity, source, item, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "item": str(item),
        "issue": issue
    })


def read_tsv(path, required=None, optional=False):
    if not path.exists():
        if optional:
            return [], []
        raise SystemExit(f"Required input file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []

        if required:
            missing = [field for field in required if field not in fieldnames]
            if missing:
                raise SystemExit(
                    f"{path} missing required columns: {', '.join(missing)}"
                )

        rows = []
        for row in reader:
            clean = {
                (key or "").strip(): (value or "").strip()
                for key, value in row.items()
                if key is not None
            }
            if any(value for value in clean.values()):
                rows.append(clean)

    return fieldnames, rows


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


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def first_value(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in (None, ""):
            return str(value).strip()
    return default


def as_int(value, default=0):
    try:
        text = str(value).strip()
        if text == "" or text.upper() in {"NA", "NAN", "."}:
            return default
        return int(float(text))
    except Exception:
        return default


def as_float(value, default=None):
    try:
        text = str(value).strip()
        if text == "" or text.upper() in {"NA", "NAN", "."}:
            return default
        text = text.replace(",", ".").rstrip("%").lstrip("<>").strip()
        return float(text)
    except Exception:
        return default


def yes(value):
    return str(value or "").strip().lower() in {"yes", "true", "1", "y"}


def split_values(value):
    if value is None:
        return []

    text = str(value).strip()
    if text == "" or text in {".", "NA", "None", "none"}:
        return []

    for sep in ["|", ","]:
        text = text.replace(sep, ";")

    values = []
    for item in text.split(";"):
        item = item.strip()
        if item and item not in {".", "NA", "None", "none"}:
            values.append(item)

    return list(dict.fromkeys(values))


def unique_join(values):
    clean = []
    for value in values:
        text = str(value or "").strip()
        if text and text not in {".", "NA", "None", "none"}:
            clean.append(text)
    return ";".join(dict.fromkeys(clean))


def quality_label(score):
    if score >= 80:
        return "pass"
    if score >= 60:
        return "review"
    return "low_confidence"


def support_bin(value):
    number = as_float(value)
    if number is None:
        return "missing"
    if number >= 0.75:
        return "high"
    if number >= 0.35:
        return "moderate"
    if number > 0:
        return "low"
    return "zero"


def pass_filter(value):
    text = str(value or "").strip()
    return text in {"PASS", ".", ""}


def interval_length(row):
    length = as_int(first_value(row, ["abs_length_bp", "length_bp"]), default=0)
    if length > 0:
        return length

    start = as_int(row.get("start"), default=0)
    end = as_int(row.get("end"), default=0)
    if start and end and end >= start:
        return end - start + 1

    return 0


normalized_fields, normalized_rows = read_tsv(
    NORMALIZED_INPUT,
    required=["variant_id", "chrom", "start", "svtype"],
    optional=False
)

sample_fields, sample_rows = read_tsv(SAMPLE_EVIDENCE_INPUT, optional=True)
effect_fields, effect_rows = read_tsv(EFFECT_INPUT, optional=True)
burden_fields, burden_rows = read_tsv(PER_SAMPLE_BURDEN_INPUT, optional=True)
burden_summary_fields, burden_summary_rows = read_tsv(BURDEN_SUMMARY_INPUT, optional=True)

if not normalized_rows:
    raise SystemExit("No normalized structural variants found.")

effect_by_variant = {}
for row in effect_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    if variant_id:
        effect_by_variant[variant_id] = row

sample_rows_by_variant = defaultdict(list)
sample_rows_by_sample = defaultdict(list)

for row in sample_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    sample = row.get("sample", "").strip()

    if variant_id:
        sample_rows_by_variant[variant_id].append(row)
    if sample:
        sample_rows_by_sample[sample].append(row)

if not sample_rows:
    add_issue(
        "WARNING",
        "SAMPLE_EVIDENCE",
        SAMPLE_EVIDENCE_INPUT,
        "Sample-level genotype support table was not found; support QC will be limited."
    )

if not effect_rows:
    add_issue(
        "WARNING",
        "EFFECT_INFERENCE",
        EFFECT_INPUT,
        "Effect inference table was not found; effect-confidence QC will be limited."
    )

variant_flag_rows = []

svtype_counter = Counter()
filter_counter = Counter()
size_counter = Counter()
quality_counter = Counter()
support_counter = Counter()
effect_counter = Counter()
confidence_counter = Counter()

for row in normalized_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    effect = effect_by_variant.get(variant_id, {})

    svtype = first_value(row, ["svtype"], "unknown")
    sv_class = first_value(row, ["sv_class"], svtype)
    size_class = first_value(row, ["size_class"], "unknown")
    filter_status = first_value(row, ["filter"], "missing")
    precision = first_value(row, ["precision"], "unknown")

    carrier_count = as_int(first_value(row, ["carrier_sample_count", "sample_count"]), default=0)
    sample_evidence = sample_rows_by_variant.get(variant_id, [])

    support_values = []
    for evidence in sample_evidence:
        if not yes(evidence.get("has_alt_genotype")):
            continue
        support = as_float(evidence.get("support_fraction"))
        if support is not None:
            support_values.append(support)

    mean_support = round(sum(support_values) / len(support_values), 4) if support_values else ""
    max_support = round(max(support_values), 4) if support_values else ""

    flags = []
    score = 100

    if not pass_filter(filter_status):
        flags.append("non_pass_filter")
        score -= 25

    if precision.upper() in {"IMPRECISE", "FALSE", "NO"}:
        flags.append("imprecise_breakpoints")
        score -= 15

    if carrier_count == 0:
        flags.append("no_carrier_sample")
        score -= 25

    if support_values and max(support_values) < 0.25:
        flags.append("low_genotype_support")
        score -= 20

    if not support_values and sample_rows:
        flags.append("missing_alt_support")
        score -= 10

    length = interval_length(row)
    if svtype not in {"BND", "TRA", "INS"} and length <= 0:
        flags.append("missing_or_invalid_length")
        score -= 15

    if yes(first_value(effect, ["repeat_overlap", "repeat_overlap"])):
        flags.append("repeat_overlap")
        score -= 5

    if yes(first_value(effect, ["segmental_duplication_overlap", "segmental_duplication_overlap"])):
        flags.append("segmental_duplication_overlap")
        score -= 5

    effect_confidence = first_value(effect, ["effect_confidence"], "not_available")
    primary_effect = first_value(effect, ["primary_sv_effect"], "not_available")

    if effect_confidence == "limited":
        flags.append("limited_effect_confidence")
        score -= 10

    score = max(score, 0)
    quality = quality_label(score)

    svtype_counter[svtype] += 1
    filter_counter[filter_status] += 1
    size_counter[size_class] += 1
    quality_counter[quality] += 1
    support_counter[support_bin(max_support)] += 1
    effect_counter[primary_effect] += 1
    confidence_counter[effect_confidence] += 1

    variant_flag_rows.append({
        "variant_id": variant_id,
        "original_id": first_value(row, ["original_id", "variant_id"]),
        "chrom": first_value(row, ["chrom"]),
        "start": first_value(row, ["start"]),
        "end": first_value(row, ["end"]),
        "svtype": svtype,
        "sv_class": sv_class,
        "size_class": size_class,
        "filter": filter_status,
        "precision": precision,
        "carrier_sample_count": carrier_count,
        "primary_sv_effect": primary_effect,
        "effect_confidence": effect_confidence,
        "mean_support_fraction": mean_support,
        "max_support_fraction": max_support,
        "quality_score": score,
        "quality_label": quality,
        "quality_flags": unique_join(flags) if flags else "none"
    })

sample_qc_rows = []

if burden_rows:
    for row in burden_rows:
        sample = row.get("sample", "").strip()
        if not sample:
            continue

        total_svs = as_int(row.get("total_carrier_svs"), default=0)
        high_conf = as_int(row.get("high_confidence_effects"), default=0)
        disease_gene_svs = as_int(row.get("disease_gene_svs"), default=0)
        fusion_candidates = as_int(row.get("fusion_candidates"), default=0)
        dosage_candidates = as_int(row.get("dosage_candidates"), default=0)
        mean_support = as_float(row.get("mean_support_fraction"))

        sample_flags = []
        sample_score = 100

        if total_svs == 0:
            sample_flags.append("no_carrier_svs")
            sample_score -= 30

        if mean_support is not None and mean_support < 0.25:
            sample_flags.append("low_mean_support")
            sample_score -= 20

        if total_svs > 0 and high_conf == 0:
            sample_flags.append("no_high_confidence_effects")
            sample_score -= 5

        sample_qc_rows.append({
            "sample": sample,
            "group": row.get("group", ""),
            "total_carrier_svs": total_svs,
            "disease_gene_svs": disease_gene_svs,
            "fusion_candidates": fusion_candidates,
            "dosage_candidates": dosage_candidates,
            "high_confidence_effects": high_conf,
            "mean_effect_score": row.get("mean_effect_score", ""),
            "mean_support_fraction": row.get("mean_support_fraction", ""),
            "sample_qc_score": max(sample_score, 0),
            "sample_qc_label": quality_label(max(sample_score, 0)),
            "sample_qc_flags": unique_join(sample_flags) if sample_flags else "none"
        })
else:
    for sample, rows in sorted(sample_rows_by_sample.items()):
        alt_rows = [row for row in rows if yes(row.get("has_alt_genotype"))]
        support_values = [
            as_float(row.get("support_fraction"))
            for row in alt_rows
            if as_float(row.get("support_fraction")) is not None
        ]

        mean_support = round(sum(support_values) / len(support_values), 4) if support_values else ""
        score = 100
        flags = []

        if not alt_rows:
            flags.append("no_carrier_svs")
            score -= 30
        if support_values and max(support_values) < 0.25:
            flags.append("low_support")
            score -= 20

        sample_qc_rows.append({
            "sample": sample,
            "group": "",
            "total_carrier_svs": len({row.get("variant_id", "") for row in alt_rows}),
            "disease_gene_svs": "",
            "fusion_candidates": "",
            "dosage_candidates": "",
            "high_confidence_effects": "",
            "mean_effect_score": "",
            "mean_support_fraction": mean_support,
            "sample_qc_score": max(score, 0),
            "sample_qc_label": quality_label(max(score, 0)),
            "sample_qc_flags": unique_join(flags) if flags else "none"
        })

svtype_rows = []
for svtype in sorted(svtype_counter):
    subset = [row for row in variant_flag_rows if row["svtype"] == svtype]
    svtype_rows.append({
        "svtype": svtype,
        "variant_count": svtype_counter[svtype],
        "pass_quality_count": sum(1 for row in subset if row["quality_label"] == "pass"),
        "review_quality_count": sum(1 for row in subset if row["quality_label"] == "review"),
        "low_confidence_count": sum(1 for row in subset if row["quality_label"] == "low_confidence"),
        "mean_quality_score": round(
            sum(as_float(row["quality_score"], 0) for row in subset) / len(subset),
            4
        ) if subset else ""
    })

filter_rows = [
    {"filter": key, "variant_count": value}
    for key, value in sorted(filter_counter.items())
]

support_rows = [
    {"support_bin": key, "variant_count": value}
    for key, value in sorted(support_counter.items())
]

effect_rows_out = []
for key, value in sorted(effect_counter.items()):
    effect_rows_out.append({
        "summary_type": "primary_sv_effect",
        "category": key,
        "variant_count": value
    })

for key, value in sorted(confidence_counter.items()):
    effect_rows_out.append({
        "summary_type": "effect_confidence",
        "category": key,
        "variant_count": value
    })

total_variants = len(variant_flag_rows)
pass_variants = quality_counter.get("pass", 0)
review_variants = quality_counter.get("review", 0)
low_confidence_variants = quality_counter.get("low_confidence", 0)
non_pass_variants = sum(
    1 for row in variant_flag_rows
    if not pass_filter(row.get("filter", ""))
)
repeat_flagged = sum(
    1 for row in variant_flag_rows
    if "repeat_overlap" in row.get("quality_flags", "")
)
segdup_flagged = sum(
    1 for row in variant_flag_rows
    if "segmental_duplication_overlap" in row.get("quality_flags", "")
)

status = "PASS"
if low_confidence_variants > 0 or non_pass_variants > 0:
    status = "WARNING"

if total_variants == 0:
    status = "FAIL"
    add_issue("ERROR", "QC", "structural variants", "No variants were available for QC.")

if non_pass_variants > 0:
    add_issue(
        "WARNING",
        "FILTER",
        "variant filters",
        f"{non_pass_variants} variant(s) do not have PASS filter status."
    )

if low_confidence_variants > 0:
    add_issue(
        "WARNING",
        "QUALITY",
        "variant quality",
        f"{low_confidence_variants} variant(s) were marked low_confidence."
    )

qc_summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "structural_variants", "value": total_variants},
    {"metric": "pass_quality_variants", "value": pass_variants},
    {"metric": "review_quality_variants", "value": review_variants},
    {"metric": "low_confidence_variants", "value": low_confidence_variants},
    {"metric": "non_pass_filter_variants", "value": non_pass_variants},
    {"metric": "repeat_overlap_flagged_variants", "value": repeat_flagged},
    {"metric": "segmental_duplication_flagged_variants", "value": segdup_flagged},
    {"metric": "samples_with_qc", "value": len(sample_qc_rows)},
    {"metric": "svtypes_observed", "value": len(svtype_counter)},
    {"metric": "effect_classes_observed", "value": len(effect_counter)}
]

write_tsv(
    VARIANT_FLAGS_OUT,
    variant_flag_rows,
    [
        "variant_id",
        "original_id",
        "chrom",
        "start",
        "end",
        "svtype",
        "sv_class",
        "size_class",
        "filter",
        "precision",
        "carrier_sample_count",
        "primary_sv_effect",
        "effect_confidence",
        "mean_support_fraction",
        "max_support_fraction",
        "quality_score",
        "quality_label",
        "quality_flags"
    ]
)

write_tsv(
    SAMPLE_QC_OUT,
    sample_qc_rows,
    [
        "sample",
        "group",
        "total_carrier_svs",
        "disease_gene_svs",
        "fusion_candidates",
        "dosage_candidates",
        "high_confidence_effects",
        "mean_effect_score",
        "mean_support_fraction",
        "sample_qc_score",
        "sample_qc_label",
        "sample_qc_flags"
    ]
)

write_tsv(
    SVTYPE_QC_OUT,
    svtype_rows,
    [
        "svtype",
        "variant_count",
        "pass_quality_count",
        "review_quality_count",
        "low_confidence_count",
        "mean_quality_score"
    ]
)

write_tsv(FILTER_QC_OUT, filter_rows, ["filter", "variant_count"])
write_tsv(SUPPORT_QC_OUT, support_rows, ["support_bin", "variant_count"])
write_tsv(EFFECT_QC_OUT, effect_rows_out, ["summary_type", "category", "variant_count"])
write_tsv(QC_SUMMARY_OUT, qc_summary_rows, ["metric", "value"])
write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": status,
    "inputs": {
        "normalized_structural_variants": str(NORMALIZED_INPUT),
        "sample_evidence": str(SAMPLE_EVIDENCE_INPUT),
        "effect_inference": str(EFFECT_INPUT),
        "per_sample_burden": str(PER_SAMPLE_BURDEN_INPUT),
        "burden_summary": str(BURDEN_SUMMARY_INPUT)
    },
    "outputs": {
        "variant_quality_flags": str(VARIANT_FLAGS_OUT),
        "sample_qc_summary": str(SAMPLE_QC_OUT),
        "svtype_qc_summary": str(SVTYPE_QC_OUT),
        "filter_status_summary": str(FILTER_QC_OUT),
        "support_distribution_summary": str(SUPPORT_QC_OUT),
        "effect_confidence_qc_summary": str(EFFECT_QC_OUT),
        "structural_variant_qc_summary": str(QC_SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_lookup = {row["metric"]: row["value"] for row in qc_summary_rows}

summary_html = []
for row in qc_summary_rows:
    summary_html.append(
        "<tr><td>{}</td><td>{}</td></tr>".format(
            html.escape(str(row["metric"])),
            html.escape(str(row["value"]))
        )
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Structural variant QC summary</title>
</head>
<body>
  <h1>Structural variant QC summary</h1>
  <p>This node summarizes structural-variant quality, filter status, genotype support, sample burden, and predicted effect confidence.</p>

  <h2>Key Results</h2>
  <ul>
    <li>Status: <code>{html.escape(str(status))}</code></li>
    <li>Structural variants: <code>{html.escape(str(summary_lookup.get("structural_variants", 0)))}</code></li>
    <li>PASS-quality variants: <code>{html.escape(str(summary_lookup.get("pass_quality_variants", 0)))}</code></li>
    <li>Review variants: <code>{html.escape(str(summary_lookup.get("review_quality_variants", 0)))}</code></li>
    <li>Low-confidence variants: <code>{html.escape(str(summary_lookup.get("low_confidence_variants", 0)))}</code></li>
  </ul>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {''.join(summary_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="variant_quality_flags.tsv">Variant quality flags</a></li>
    <li><a href="sample_qc_summary.tsv">Sample QC summary</a></li>
    <li><a href="svtype_qc_summary.tsv">SV type QC summary</a></li>
    <li><a href="filter_status_summary.tsv">Filter status summary</a></li>
    <li><a href="support_distribution_summary.tsv">Support distribution summary</a></li>
    <li><a href="effect_confidence_qc_summary.tsv">Effect confidence QC summary</a></li>
    <li><a href="structural_variant_qc_summary.tsv">Structural variant QC summary</a></li>
    <li><a href="structural_variant_qc_issues.csv">QC issues</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("Structural variant QC summary complete.")
print(f"Status: {status}")
print(f"Structural variants: {total_variants}")
print(f"PASS-quality variants: {pass_variants}")
print(f"Review variants: {review_variants}")
print(f"Low-confidence variants: {low_confidence_variants}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Structural variant QC failed. See {ISSUES_OUT}")