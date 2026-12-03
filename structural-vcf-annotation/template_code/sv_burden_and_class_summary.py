#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("sv_burden_and_class_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

EFFECT_INPUT = Path("infer_dosage_and_fusion_effects/sv_effect_inference.tsv")
SAMPLE_EVIDENCE_INPUT = Path("normalize_and_classify_svs/structural_variant_sample_evidence.tsv")
METADATA_CANDIDATES = [
    Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    Path("prepare_sample_metadata/sample_metadata.tsv"),
]

PER_SAMPLE_BURDEN_OUT = OUTDIR / "per_sample_sv_burden.tsv"
PER_SAMPLE_SVTYPE_OUT = OUTDIR / "per_sample_svtype_counts.tsv"
PER_SAMPLE_CLASS_OUT = OUTDIR / "per_sample_sv_class_counts.tsv"
PER_SAMPLE_SIZE_OUT = OUTDIR / "per_sample_size_class_counts.tsv"
PER_SAMPLE_EFFECT_OUT = OUTDIR / "per_sample_effect_counts.tsv"
COHORT_CLASS_OUT = OUTDIR / "cohort_sv_class_summary.tsv"
COHORT_EFFECT_OUT = OUTDIR / "cohort_effect_summary.tsv"
CARRIER_VARIANT_OUT = OUTDIR / "carrier_variant_summary.tsv"
RECURRENT_SV_OUT = OUTDIR / "recurrent_structural_variants.tsv"
BURDEN_SUMMARY_OUT = OUTDIR / "burden_summary.tsv"
ISSUES_OUT = OUTDIR / "sv_burden_summary_issues.csv"
MANIFEST_OUT = OUTDIR / "sv_burden_summary_manifest.json"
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
        return float(text)
    except Exception:
        return default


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


def yes(value):
    return str(value or "").strip().lower() in {"yes", "true", "1", "y"}


def load_metadata():
    for path in METADATA_CANDIDATES:
        if path.exists():
            fields, rows = read_tsv(path, optional=True)
            if rows:
                sample_col = "sample" if "sample" in fields else fields[0]
                return path, sample_col, rows
    return None, "sample", []


def sample_group(row):
    for key in ["analysis_group", "phenotype", "status", "condition", "group", "sample_type"]:
        value = row.get(key, "").strip()
        if value:
            return value
    return "unassigned"


def carrier_rows_by_sample(sample_rows):
    by_sample = defaultdict(list)
    by_variant = defaultdict(list)

    for row in sample_rows:
        variant_id = first_value(row, ["variant_id", "original_id"])
        sample = row.get("sample", "").strip()

        if not variant_id or not sample:
            continue

        if not yes(row.get("has_alt_genotype")):
            continue

        by_sample[sample].append(row)
        by_variant[variant_id].append(row)

    return by_sample, by_variant


def carrier_rows_from_effect_table(effect_rows):
    by_sample = defaultdict(list)
    by_variant = defaultdict(list)

    for row in effect_rows:
        variant_id = first_value(row, ["variant_id", "original_id"])
        samples = split_values(first_value(row, ["carrier_samples_effect", "carrier_samples"]))

        for sample in samples:
            synthetic = {
                "variant_id": variant_id,
                "sample": sample,
                "has_alt_genotype": "yes",
                "support_fraction": first_value(row, ["max_support_fraction_effect"])
            }
            by_sample[sample].append(synthetic)
            by_variant[variant_id].append(synthetic)

    return by_sample, by_variant


effect_fields, effect_rows = read_tsv(
    EFFECT_INPUT,
    required=["variant_id", "svtype", "primary_sv_effect"]
)

sample_fields, sample_rows = read_tsv(SAMPLE_EVIDENCE_INPUT, optional=True)

if not effect_rows:
    raise SystemExit("No SV effect rows found.")

if sample_rows:
    carriers_by_sample, carriers_by_variant = carrier_rows_by_sample(sample_rows)
else:
    add_issue(
        "WARNING",
        "SAMPLE_EVIDENCE",
        SAMPLE_EVIDENCE_INPUT,
        "Sample-level evidence table was not found; carrier burden is inferred from carrier sample columns in the effect table."
    )
    carriers_by_sample, carriers_by_variant = carrier_rows_from_effect_table(effect_rows)

metadata_path, metadata_sample_col, metadata_rows = load_metadata()

metadata_by_sample = {}
for row in metadata_rows:
    sample = row.get(metadata_sample_col, "").strip()
    if sample:
        metadata_by_sample[sample] = row

all_samples = sorted(set(carriers_by_sample) | set(metadata_by_sample))

if not all_samples:
    add_issue(
        "WARNING",
        "SAMPLES",
        "sample list",
        "No sample list could be resolved from sample evidence or metadata."
    )

effect_by_variant = {}
for row in effect_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    if variant_id:
        effect_by_variant[variant_id] = row

sample_variant_ids = defaultdict(set)
for sample, rows in carriers_by_sample.items():
    for row in rows:
        variant_id = first_value(row, ["variant_id", "original_id"])
        if variant_id:
            sample_variant_ids[sample].add(variant_id)

per_sample_burden = []
per_sample_svtype = []
per_sample_class = []
per_sample_size = []
per_sample_effect = []

cohort_svtype_counter = Counter()
cohort_class_counter = Counter()
cohort_size_counter = Counter()
cohort_effect_counter = Counter()
cohort_confidence_counter = Counter()

for sample in all_samples:
    variant_ids = sorted(sample_variant_ids.get(sample, set()))
    metadata = metadata_by_sample.get(sample, {})
    group = sample_group(metadata)

    svtype_counter = Counter()
    class_counter = Counter()
    size_counter = Counter()
    effect_counter = Counter()
    confidence_counter = Counter()

    disease_count = 0
    known_count = 0
    fusion_count = 0
    dosage_count = 0
    disruption_count = 0
    high_confidence_count = 0
    pathogenic_known_count = 0
    total_score = 0
    scored_count = 0

    support_values = []

    for variant_id in variant_ids:
        sv = effect_by_variant.get(variant_id)
        if not sv:
            continue

        svtype = first_value(sv, ["svtype"], "unknown")
        sv_class = first_value(sv, ["sv_class"], svtype or "unknown")
        size_class = first_value(sv, ["size_class"], "unknown")
        primary_effect = first_value(sv, ["primary_sv_effect"], "unknown")
        confidence = first_value(sv, ["effect_confidence"], "unknown")

        svtype_counter[svtype] += 1
        class_counter[sv_class] += 1
        size_counter[size_class] += 1
        effect_counter[primary_effect] += 1
        confidence_counter[confidence] += 1

        if as_int(sv.get("disease_gene_match_count")) > 0:
            disease_count += 1
        if as_int(sv.get("known_sv_match_count")) > 0:
            known_count += 1
        if yes(sv.get("fusion_candidate")):
            fusion_count += 1
        if yes(sv.get("dosage_candidate")):
            dosage_count += 1
        if yes(sv.get("gene_disruption_candidate")):
            disruption_count += 1
        if confidence == "high":
            high_confidence_count += 1

        clinical_classes = split_values(sv.get("known_sv_clinical_classes", ""))
        if any("PATHOGENIC" in value.upper() and "BENIGN" not in value.upper() for value in clinical_classes):
            pathogenic_known_count += 1

        score = as_float(sv.get("effect_score"))
        if score is not None:
            total_score += score
            scored_count += 1

    for row in carriers_by_sample.get(sample, []):
        support = as_float(row.get("support_fraction"))
        if support is not None:
            support_values.append(support)

    for key, value in svtype_counter.items():
        per_sample_svtype.append({
            "sample": sample,
            "group": group,
            "svtype": key,
            "variant_count": value
        })

    for key, value in class_counter.items():
        per_sample_class.append({
            "sample": sample,
            "group": group,
            "sv_class": key,
            "variant_count": value
        })

    for key, value in size_counter.items():
        per_sample_size.append({
            "sample": sample,
            "group": group,
            "size_class": key,
            "variant_count": value
        })

    for key, value in effect_counter.items():
        per_sample_effect.append({
            "sample": sample,
            "group": group,
            "primary_sv_effect": key,
            "variant_count": value
        })

    per_sample_burden.append({
        "sample": sample,
        "group": group,
        "total_carrier_svs": len(variant_ids),
        "deletions": svtype_counter.get("DEL", 0),
        "duplications": svtype_counter.get("DUP", 0) + svtype_counter.get("CNV", 0),
        "inversions": svtype_counter.get("INV", 0),
        "insertions": svtype_counter.get("INS", 0),
        "breakends": svtype_counter.get("BND", 0) + svtype_counter.get("TRA", 0),
        "known_sv_matches": known_count,
        "known_pathogenic_sv_matches": pathogenic_known_count,
        "disease_gene_svs": disease_count,
        "fusion_candidates": fusion_count,
        "dosage_candidates": dosage_count,
        "gene_disruption_candidates": disruption_count,
        "high_confidence_effects": high_confidence_count,
        "mean_effect_score": round(total_score / scored_count, 4) if scored_count else "",
        "mean_support_fraction": round(sum(support_values) / len(support_values), 4) if support_values else "",
        "variant_ids": unique_join(variant_ids)
    })

for variant_id, sv in effect_by_variant.items():
    cohort_svtype_counter[first_value(sv, ["svtype"], "unknown")] += 1
    cohort_class_counter[first_value(sv, ["sv_class"], first_value(sv, ["svtype"], "unknown"))] += 1
    cohort_size_counter[first_value(sv, ["size_class"], "unknown")] += 1
    cohort_effect_counter[first_value(sv, ["primary_sv_effect"], "unknown")] += 1
    cohort_confidence_counter[first_value(sv, ["effect_confidence"], "unknown")] += 1

cohort_class_rows = []
for label, counter_name, counter in [
    ("svtype", "svtype", cohort_svtype_counter),
    ("sv_class", "sv_class", cohort_class_counter),
    ("size_class", "size_class", cohort_size_counter),
]:
    for key, count in sorted(counter.items()):
        cohort_class_rows.append({
            "category_type": label,
            "category": key,
            "variant_count": count
        })

cohort_effect_rows = []
for key, count in sorted(cohort_effect_counter.items()):
    cohort_effect_rows.append({
        "summary_type": "primary_sv_effect",
        "category": key,
        "variant_count": count
    })

for key, count in sorted(cohort_confidence_counter.items()):
    cohort_effect_rows.append({
        "summary_type": "effect_confidence",
        "category": key,
        "variant_count": count
    })

carrier_variant_rows = []
recurrent_rows = []

for variant_id, carrier_rows in sorted(carriers_by_variant.items()):
    sv = effect_by_variant.get(variant_id, {})
    samples = sorted({row.get("sample", "") for row in carrier_rows if row.get("sample", "")})

    support_values = []
    for row in carrier_rows:
        support = as_float(row.get("support_fraction"))
        if support is not None:
            support_values.append(support)

    carrier_row = {
        "variant_id": variant_id,
        "original_id": first_value(sv, ["original_id", "variant_id"]),
        "svtype": first_value(sv, ["svtype"]),
        "sv_class": first_value(sv, ["sv_class"]),
        "size_class": first_value(sv, ["size_class"]),
        "primary_sv_effect": first_value(sv, ["primary_sv_effect"]),
        "effect_confidence": first_value(sv, ["effect_confidence"]),
        "effect_score": first_value(sv, ["effect_score"]),
        "carrier_sample_count": len(samples),
        "carrier_samples": unique_join(samples),
        "mean_support_fraction": round(sum(support_values) / len(support_values), 4) if support_values else "",
        "disease_genes": first_value(sv, ["disease_genes"]),
        "known_sv_clinical_classes": first_value(sv, ["known_sv_clinical_classes"])
    }

    carrier_variant_rows.append(carrier_row)

    if len(samples) > 1:
        recurrent_rows.append(carrier_row)

summary_rows = [
    {"metric": "samples", "value": len(all_samples)},
    {"metric": "structural_variants", "value": len(effect_rows)},
    {"metric": "carrier_variant_rows", "value": len(carrier_variant_rows)},
    {"metric": "recurrent_structural_variants", "value": len(recurrent_rows)},
    {
        "metric": "variants_with_disease_gene_annotation",
        "value": sum(1 for row in effect_rows if as_int(row.get("disease_gene_match_count")) > 0)
    },
    {
        "metric": "variants_with_known_sv_annotation",
        "value": sum(1 for row in effect_rows if as_int(row.get("known_sv_match_count")) > 0)
    },
    {
        "metric": "fusion_candidate_variants",
        "value": sum(1 for row in effect_rows if yes(row.get("fusion_candidate")))
    },
    {
        "metric": "dosage_candidate_variants",
        "value": sum(1 for row in effect_rows if yes(row.get("dosage_candidate")))
    },
    {
        "metric": "gene_disruption_candidate_variants",
        "value": sum(1 for row in effect_rows if yes(row.get("gene_disruption_candidate")))
    },
    {
        "metric": "high_confidence_effects",
        "value": sum(1 for row in effect_rows if row.get("effect_confidence") == "high")
    }
]

write_tsv(
    PER_SAMPLE_BURDEN_OUT,
    per_sample_burden,
    [
        "sample",
        "group",
        "total_carrier_svs",
        "deletions",
        "duplications",
        "inversions",
        "insertions",
        "breakends",
        "known_sv_matches",
        "known_pathogenic_sv_matches",
        "disease_gene_svs",
        "fusion_candidates",
        "dosage_candidates",
        "gene_disruption_candidates",
        "high_confidence_effects",
        "mean_effect_score",
        "mean_support_fraction",
        "variant_ids"
    ]
)

write_tsv(PER_SAMPLE_SVTYPE_OUT, per_sample_svtype, ["sample", "group", "svtype", "variant_count"])
write_tsv(PER_SAMPLE_CLASS_OUT, per_sample_class, ["sample", "group", "sv_class", "variant_count"])
write_tsv(PER_SAMPLE_SIZE_OUT, per_sample_size, ["sample", "group", "size_class", "variant_count"])
write_tsv(PER_SAMPLE_EFFECT_OUT, per_sample_effect, ["sample", "group", "primary_sv_effect", "variant_count"])
write_tsv(COHORT_CLASS_OUT, cohort_class_rows, ["category_type", "category", "variant_count"])
write_tsv(COHORT_EFFECT_OUT, cohort_effect_rows, ["summary_type", "category", "variant_count"])
write_tsv(
    CARRIER_VARIANT_OUT,
    carrier_variant_rows,
    [
        "variant_id",
        "original_id",
        "svtype",
        "sv_class",
        "size_class",
        "primary_sv_effect",
        "effect_confidence",
        "effect_score",
        "carrier_sample_count",
        "carrier_samples",
        "mean_support_fraction",
        "disease_genes",
        "known_sv_clinical_classes"
    ]
)
write_tsv(
    RECURRENT_SV_OUT,
    recurrent_rows,
    [
        "variant_id",
        "original_id",
        "svtype",
        "sv_class",
        "size_class",
        "primary_sv_effect",
        "effect_confidence",
        "effect_score",
        "carrier_sample_count",
        "carrier_samples",
        "mean_support_fraction",
        "disease_genes",
        "known_sv_clinical_classes"
    ]
)
write_tsv(BURDEN_SUMMARY_OUT, summary_rows, ["metric", "value"])
write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": "PASS" if not any(row["severity"] == "ERROR" for row in issues) else "FAIL",
    "inputs": {
        "effect_inference": str(EFFECT_INPUT),
        "sample_evidence": str(SAMPLE_EVIDENCE_INPUT),
        "sample_metadata": str(metadata_path) if metadata_path else ""
    },
    "outputs": {
        "per_sample_sv_burden": str(PER_SAMPLE_BURDEN_OUT),
        "per_sample_svtype_counts": str(PER_SAMPLE_SVTYPE_OUT),
        "per_sample_sv_class_counts": str(PER_SAMPLE_CLASS_OUT),
        "per_sample_size_class_counts": str(PER_SAMPLE_SIZE_OUT),
        "per_sample_effect_counts": str(PER_SAMPLE_EFFECT_OUT),
        "cohort_sv_class_summary": str(COHORT_CLASS_OUT),
        "cohort_effect_summary": str(COHORT_EFFECT_OUT),
        "carrier_variant_summary": str(CARRIER_VARIANT_OUT),
        "recurrent_structural_variants": str(RECURRENT_SV_OUT),
        "burden_summary": str(BURDEN_SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

summary_html_rows = []
for row in summary_rows:
    summary_html_rows.append(
        "<tr><td>{}</td><td>{}</td></tr>".format(
            html.escape(str(row["metric"])),
            html.escape(str(row["value"]))
        )
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SV burden and class summary</title>
</head>
<body>
  <h1>SV burden and class summary</h1>
  <p>This node summarizes structural-variant burden across samples, classes, sizes, and predicted effects.</p>

  <h2>Key Results</h2>
  <ul>
    <li>Samples: <code>{html.escape(str(summary_lookup.get("samples", 0)))}</code></li>
    <li>Structural variants: <code>{html.escape(str(summary_lookup.get("structural_variants", 0)))}</code></li>
    <li>Recurrent structural variants: <code>{html.escape(str(summary_lookup.get("recurrent_structural_variants", 0)))}</code></li>
    <li>Fusion candidates: <code>{html.escape(str(summary_lookup.get("fusion_candidate_variants", 0)))}</code></li>
    <li>Dosage candidates: <code>{html.escape(str(summary_lookup.get("dosage_candidate_variants", 0)))}</code></li>
  </ul>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {''.join(summary_html_rows)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="per_sample_sv_burden.tsv">Per-sample SV burden</a></li>
    <li><a href="per_sample_svtype_counts.tsv">Per-sample SV type counts</a></li>
    <li><a href="per_sample_sv_class_counts.tsv">Per-sample SV class counts</a></li>
    <li><a href="per_sample_size_class_counts.tsv">Per-sample size-class counts</a></li>
    <li><a href="per_sample_effect_counts.tsv">Per-sample effect counts</a></li>
    <li><a href="cohort_sv_class_summary.tsv">Cohort SV class summary</a></li>
    <li><a href="cohort_effect_summary.tsv">Cohort effect summary</a></li>
    <li><a href="carrier_variant_summary.tsv">Carrier variant summary</a></li>
    <li><a href="recurrent_structural_variants.tsv">Recurrent structural variants</a></li>
    <li><a href="burden_summary.tsv">Burden summary</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("SV burden and class summary complete.")
print(f"Status: {manifest['status']}")
print(f"Samples: {len(all_samples)}")
print(f"Structural variants: {len(effect_rows)}")
print(f"Recurrent structural variants: {len(recurrent_rows)}")
print(f"Outputs written to: {OUTDIR}")

if manifest["status"] == "FAIL":
    raise SystemExit(f"SV burden and class summary failed. See {ISSUES_OUT}")