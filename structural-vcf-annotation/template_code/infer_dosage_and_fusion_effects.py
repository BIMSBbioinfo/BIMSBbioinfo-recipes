#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("infer_dosage_and_fusion_effects")
OUTDIR.mkdir(parents=True, exist_ok=True)

PRIMARY_INPUT = Path("add_known_sv_and_disease_gene_annotations/known_disease_annotated_structural_variants.tsv")
FALLBACK_INPUT = Path("annotate_sv_genomic_context/annotated_structural_variants.tsv")
SAMPLE_EVIDENCE_INPUT = Path("normalize_and_classify_svs/structural_variant_sample_evidence.tsv")
DISEASE_MATCHES_INPUT = Path("add_known_sv_and_disease_gene_annotations/disease_gene_matches.tsv")

EFFECTS_OUT = OUTDIR / "sv_effect_inference.tsv"
FUSION_OUT = OUTDIR / "fusion_candidate_events.tsv"
DOSAGE_OUT = OUTDIR / "dosage_candidate_events.tsv"
GENE_EFFECT_OUT = OUTDIR / "gene_effect_summary.tsv"
SUMMARY_OUT = OUTDIR / "effect_summary.tsv"
ISSUES_OUT = OUTDIR / "effect_inference_issues.csv"
MANIFEST_OUT = OUTDIR / "effect_inference_manifest.json"
REPORT_OUT = OUTDIR / "report.html"


issues = []


def add_issue(severity, source, item, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "item": str(item),
        "issue": issue
    })


def read_tsv(path, required=None, optional=True):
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
    path.parent.mkdir(parents=True, exist_ok=True)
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


def normalize_key(value):
    return str(value or "").strip().upper()


def max_numeric(values):
    parsed = []
    for value in values:
        number = as_float(value)
        if number is not None:
            parsed.append(number)
    return max(parsed) if parsed else ""


def collect_variant_genes(row):
    genes = []

    for field in [
        "overlapping_genes",
        "breakpoint_genes",
        "nearest_gene_name",
        "disease_genes"
    ]:
        genes.extend(split_values(row.get(field, "")))

    return list(dict.fromkeys(gene for gene in genes if gene))


def collect_breakpoint_genes(row):
    genes = split_values(row.get("breakpoint_genes", ""))
    if not genes:
        genes = split_values(row.get("disease_genes", ""))
    return list(dict.fromkeys(genes))


def disease_categories(row):
    return [normalize_key(value) for value in split_values(row.get("disease_gene_categories", ""))]


def clinical_classes(row):
    return [normalize_key(value) for value in split_values(row.get("known_sv_clinical_classes", ""))]


def evidence_level_weight(value):
    text = normalize_key(value)
    if text in {"HIGH", "CURATED", "CLINICAL", "KNOWN"}:
        return 3
    if text in {"MODERATE", "LITERATURE"}:
        return 2
    if text in {"LOW", "PREDICTED"}:
        return 1
    return 0


def sv_size_weight(size_class):
    text = normalize_key(size_class)
    if "MEGA" in text or "LARGE" in text:
        return 2
    if "MEDIUM" in text:
        return 1
    return 0


def infer_primary_effect(row):
    svtype = normalize_key(first_value(row, ["svtype", "SVTYPE"]))
    sv_class = normalize_key(first_value(row, ["sv_class"]))
    predicted_context = normalize_key(first_value(row, ["predicted_structural_effect"]))
    categories = disease_categories(row)

    has_disease_gene = as_int(row.get("disease_gene_match_count")) > 0
    has_gene_overlap = as_int(row.get("overlapping_gene_count")) > 0
    has_breakpoint_gene = as_int(row.get("breakpoint_gene_count")) > 0
    has_known_pathogenic = any("PATHOGENIC" in value and "BENIGN" not in value for value in clinical_classes(row))

    if svtype in {"BND", "TRA"}:
        if has_breakpoint_gene or has_disease_gene:
            return "fusion_candidate"
        return "intergenic_breakend"

    if svtype == "DEL":
        if has_disease_gene or has_gene_overlap:
            return "dosage_loss_candidate"
        return "intergenic_deletion"

    if svtype in {"DUP", "CNV"} or sv_class in {"DUP", "COPY_GAIN"}:
        if has_disease_gene or has_gene_overlap:
            return "copy_gain_candidate"
        return "intergenic_copy_gain"

    if svtype == "INV":
        if has_breakpoint_gene or has_gene_overlap or has_disease_gene:
            return "gene_disruption_candidate"
        return "intergenic_inversion"

    if svtype == "INS":
        if has_breakpoint_gene or has_gene_overlap or has_disease_gene:
            return "insertional_disruption_candidate"
        return "intergenic_insertion"

    if "BREAKEND" in predicted_context or "FUSION" in predicted_context:
        return "fusion_candidate"

    if has_known_pathogenic:
        return "known_pathogenic_sv_candidate"

    if has_disease_gene:
        return "disease_gene_context_candidate"

    return "unclassified_structural_variant"


def infer_effect_direction(row, primary_effect):
    svtype = normalize_key(first_value(row, ["svtype", "SVTYPE"]))

    if primary_effect == "dosage_loss_candidate" or svtype == "DEL":
        return "loss"
    if primary_effect == "copy_gain_candidate" or svtype in {"DUP", "CNV"}:
        return "gain"
    if primary_effect in {"fusion_candidate", "gene_disruption_candidate", "insertional_disruption_candidate"}:
        return "rearrangement_or_disruption"
    return "unknown"


def calculate_effect_score(row, primary_effect, sample_count):
    score = 0

    if primary_effect in {"fusion_candidate", "dosage_loss_candidate", "copy_gain_candidate"}:
        score += 4
    elif primary_effect in {
        "gene_disruption_candidate",
        "insertional_disruption_candidate",
        "known_pathogenic_sv_candidate",
        "disease_gene_context_candidate"
    }:
        score += 3
    elif primary_effect.startswith("intergenic"):
        score += 0
    else:
        score += 1

    if as_int(row.get("disease_gene_match_count")) > 0:
        score += 3

    if as_int(row.get("known_sv_match_count")) > 0:
        score += 2

    classes = clinical_classes(row)
    if any("PATHOGENIC" in value and "BENIGN" not in value for value in classes):
        score += 4
    elif classes:
        score += 1

    max_pop_freq = as_float(row.get("max_known_population_frequency"))
    if max_pop_freq is not None:
        if max_pop_freq <= 0.001:
            score += 2
        elif max_pop_freq <= 0.01:
            score += 1
        elif max_pop_freq >= 0.05:
            score -= 2

    score += sv_size_weight(row.get("size_class", ""))

    if sample_count == 1:
        score += 1

    if row.get("repeat_overlap", "").lower() in {"true", "yes", "1"}:
        score -= 1

    if row.get("segmental_duplication_overlap", "").lower() in {"true", "yes", "1"}:
        score -= 1

    evidence_levels = split_values(row.get("disease_gene_evidence_levels", ""))
    if evidence_levels:
        score += max(evidence_level_weight(value) for value in evidence_levels)

    return max(score, 0)


def confidence_from_score(score):
    if score >= 10:
        return "high"
    if score >= 6:
        return "moderate"
    if score >= 3:
        return "low"
    return "limited"


def get_samples_by_variant(sample_rows):
    by_variant = defaultdict(list)

    for row in sample_rows:
        variant_id = first_value(row, ["variant_id", "original_id"])
        if not variant_id:
            continue

        has_alt = row.get("has_alt_genotype", "").lower() in {"true", "yes", "1"}
        if not has_alt:
            continue

        by_variant[variant_id].append(row)

    return by_variant


def carrier_summary(rows):
    samples = []
    support_values = []

    for row in rows:
        sample = row.get("sample", "")
        if sample:
            samples.append(sample)

        support = as_float(row.get("support_fraction"))
        if support is not None:
            support_values.append(support)

    return {
        "carrier_sample_count": len(set(samples)),
        "carrier_samples": unique_join(samples),
        "max_support_fraction": max(support_values) if support_values else "",
        "mean_support_fraction": round(sum(support_values) / len(support_values), 4) if support_values else ""
    }


sv_input = PRIMARY_INPUT if PRIMARY_INPUT.exists() else FALLBACK_INPUT

sv_fields, sv_rows = read_tsv(
    sv_input,
    required=["variant_id", "chrom", "start", "svtype"],
    optional=False
)

sample_fields, sample_rows = read_tsv(SAMPLE_EVIDENCE_INPUT, optional=True)
disease_match_fields, disease_match_rows = read_tsv(DISEASE_MATCHES_INPUT, optional=True)

if not sv_rows:
    raise SystemExit("No structural variants found for effect inference.")

if not sample_rows:
    add_issue(
        "WARNING",
        "SAMPLE_EVIDENCE",
        SAMPLE_EVIDENCE_INPUT,
        "Sample-level genotype evidence was not found; carrier support will be inferred from variant-level columns only."
    )

sample_rows_by_variant = get_samples_by_variant(sample_rows)

effect_rows = []
fusion_rows = []
dosage_rows = []
gene_effect_records = []

for row in sv_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    primary_effect = infer_primary_effect(row)
    effect_direction = infer_effect_direction(row, primary_effect)

    evidence_rows = sample_rows_by_variant.get(variant_id, [])
    carriers = carrier_summary(evidence_rows)

    carrier_sample_count = carriers["carrier_sample_count"]
    if carrier_sample_count == 0:
        carrier_sample_count = as_int(row.get("carrier_sample_count"), default=0)

    if not carriers["carrier_samples"]:
        carriers["carrier_samples"] = row.get("carrier_samples", "")

    score = calculate_effect_score(row, primary_effect, carrier_sample_count)
    confidence = confidence_from_score(score)

    affected_genes = collect_variant_genes(row)
    breakpoint_genes = collect_breakpoint_genes(row)
    disease_genes = split_values(row.get("disease_genes", ""))

    effect_row = dict(row)
    effect_row.update({
        "primary_sv_effect": primary_effect,
        "effect_direction": effect_direction,
        "effect_confidence": confidence,
        "effect_score": score,
        "affected_genes_for_effect": unique_join(affected_genes),
        "breakpoint_genes_for_effect": unique_join(breakpoint_genes),
        "candidate_disease_genes_for_effect": unique_join(disease_genes),
        "carrier_sample_count_effect": carrier_sample_count,
        "carrier_samples_effect": carriers["carrier_samples"],
        "max_support_fraction_effect": carriers["max_support_fraction"],
        "mean_support_fraction_effect": carriers["mean_support_fraction"],
        "fusion_candidate": "yes" if primary_effect == "fusion_candidate" else "no",
        "dosage_candidate": "yes" if primary_effect in {"dosage_loss_candidate", "copy_gain_candidate"} else "no",
        "gene_disruption_candidate": "yes" if primary_effect in {
            "gene_disruption_candidate",
            "insertional_disruption_candidate",
            "fusion_candidate"
        } else "no",
        "effect_rationale": ""
    })

    rationale = []
    if row.get("predicted_structural_effect"):
        rationale.append(row["predicted_structural_effect"])
    if disease_genes:
        rationale.append("disease genes: " + unique_join(disease_genes))
    if row.get("known_sv_clinical_classes"):
        rationale.append("known SV classes: " + row["known_sv_clinical_classes"])
    if row.get("repeat_overlap", "").lower() in {"true", "yes", "1"}:
        rationale.append("repeat overlap")
    if row.get("segmental_duplication_overlap", "").lower() in {"true", "yes", "1"}:
        rationale.append("segmental duplication overlap")

    effect_row["effect_rationale"] = "; ".join(rationale) if rationale else "SV type and genomic context"

    effect_rows.append(effect_row)

    if primary_effect == "fusion_candidate":
        fusion_rows.append({
            "variant_id": variant_id,
            "original_id": first_value(row, ["original_id", "variant_id"]),
            "event_id": first_value(row, ["event_id"]),
            "mate_id": first_value(row, ["mate_id"]),
            "chrom": first_value(row, ["chrom"]),
            "start": first_value(row, ["start"]),
            "mate_chrom": first_value(row, ["mate_chrom"]),
            "mate_pos": first_value(row, ["mate_pos"]),
            "svtype": first_value(row, ["svtype"]),
            "breakpoint_genes": unique_join(breakpoint_genes),
            "disease_genes": unique_join(disease_genes),
            "carrier_samples": carriers["carrier_samples"],
            "effect_score": score,
            "effect_confidence": confidence,
            "rationale": effect_row["effect_rationale"]
        })

    if primary_effect in {"dosage_loss_candidate", "copy_gain_candidate"}:
        dosage_rows.append({
            "variant_id": variant_id,
            "original_id": first_value(row, ["original_id", "variant_id"]),
            "chrom": first_value(row, ["chrom"]),
            "start": first_value(row, ["start"]),
            "end": first_value(row, ["end"]),
            "svtype": first_value(row, ["svtype"]),
            "effect_direction": effect_direction,
            "affected_genes": unique_join(affected_genes),
            "disease_genes": unique_join(disease_genes),
            "carrier_samples": carriers["carrier_samples"],
            "known_sv_clinical_classes": row.get("known_sv_clinical_classes", ""),
            "max_known_population_frequency": row.get("max_known_population_frequency", ""),
            "effect_score": score,
            "effect_confidence": confidence,
            "rationale": effect_row["effect_rationale"]
        })

    for gene in affected_genes:
        gene_effect_records.append({
            "gene": gene,
            "variant_id": variant_id,
            "svtype": first_value(row, ["svtype"]),
            "primary_sv_effect": primary_effect,
            "effect_direction": effect_direction,
            "effect_confidence": confidence,
            "effect_score": score,
            "is_disease_gene": "yes" if normalize_key(gene) in {normalize_key(x) for x in disease_genes} else "no",
            "carrier_samples": carriers["carrier_samples"]
        })

effect_extra_fields = [
    "primary_sv_effect",
    "effect_direction",
    "effect_confidence",
    "effect_score",
    "affected_genes_for_effect",
    "breakpoint_genes_for_effect",
    "candidate_disease_genes_for_effect",
    "carrier_sample_count_effect",
    "carrier_samples_effect",
    "max_support_fraction_effect",
    "mean_support_fraction_effect",
    "fusion_candidate",
    "dosage_candidate",
    "gene_disruption_candidate",
    "effect_rationale"
]

effect_fields = sv_fields + [field for field in effect_extra_fields if field not in sv_fields]

fusion_fields = [
    "variant_id",
    "original_id",
    "event_id",
    "mate_id",
    "chrom",
    "start",
    "mate_chrom",
    "mate_pos",
    "svtype",
    "breakpoint_genes",
    "disease_genes",
    "carrier_samples",
    "effect_score",
    "effect_confidence",
    "rationale"
]

dosage_fields = [
    "variant_id",
    "original_id",
    "chrom",
    "start",
    "end",
    "svtype",
    "effect_direction",
    "affected_genes",
    "disease_genes",
    "carrier_samples",
    "known_sv_clinical_classes",
    "max_known_population_frequency",
    "effect_score",
    "effect_confidence",
    "rationale"
]

gene_effect_fields = [
    "gene",
    "variant_id",
    "svtype",
    "primary_sv_effect",
    "effect_direction",
    "effect_confidence",
    "effect_score",
    "is_disease_gene",
    "carrier_samples"
]

write_tsv(EFFECTS_OUT, effect_rows, effect_fields)
write_tsv(FUSION_OUT, fusion_rows, fusion_fields)
write_tsv(DOSAGE_OUT, dosage_rows, dosage_fields)
write_tsv(GENE_EFFECT_OUT, gene_effect_records, gene_effect_fields)

effect_counter = Counter(row["primary_sv_effect"] for row in effect_rows)
confidence_counter = Counter(row["effect_confidence"] for row in effect_rows)

summary_rows = [
    {"metric": "structural_variants", "value": len(effect_rows)},
    {"metric": "fusion_candidate_variants", "value": len(fusion_rows)},
    {"metric": "dosage_candidate_variants", "value": len(dosage_rows)},
    {
        "metric": "gene_disruption_candidate_variants",
        "value": sum(1 for row in effect_rows if row["gene_disruption_candidate"] == "yes")
    },
    {
        "metric": "high_confidence_effects",
        "value": sum(1 for row in effect_rows if row["effect_confidence"] == "high")
    },
    {
        "metric": "moderate_confidence_effects",
        "value": sum(1 for row in effect_rows if row["effect_confidence"] == "moderate")
    },
    {"metric": "affected_gene_effect_rows", "value": len(gene_effect_records)}
]

for effect_name, count in sorted(effect_counter.items()):
    summary_rows.append({
        "metric": f"effect_class_{effect_name}",
        "value": count
    })

for confidence, count in sorted(confidence_counter.items()):
    summary_rows.append({
        "metric": f"confidence_{confidence}",
        "value": count
    })

write_tsv(SUMMARY_OUT, summary_rows, ["metric", "value"])
write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": "PASS" if not any(row["severity"] == "ERROR" for row in issues) else "FAIL",
    "inputs": {
        "sv_annotations": str(sv_input),
        "sample_evidence": str(SAMPLE_EVIDENCE_INPUT),
        "disease_matches": str(DISEASE_MATCHES_INPUT)
    },
    "outputs": {
        "sv_effect_inference": str(EFFECTS_OUT),
        "fusion_candidate_events": str(FUSION_OUT),
        "dosage_candidate_events": str(DOSAGE_OUT),
        "gene_effect_summary": str(GENE_EFFECT_OUT),
        "effect_summary": str(SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

html_rows = []
for row in summary_rows:
    html_rows.append(
        "<tr><td>{}</td><td>{}</td></tr>".format(
            html.escape(str(row["metric"])),
            html.escape(str(row["value"]))
        )
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SV dosage and fusion effect inference</title>
</head>
<body>
  <h1>SV dosage and fusion effect inference</h1>
  <p>This node infers candidate dosage, disruption, and fusion effects from structural-variant annotations.</p>

  <h2>Key Results</h2>
  <ul>
    <li>Structural variants: <code>{html.escape(str(summary_lookup.get("structural_variants", 0)))}</code></li>
    <li>Fusion candidates: <code>{html.escape(str(summary_lookup.get("fusion_candidate_variants", 0)))}</code></li>
    <li>Dosage candidates: <code>{html.escape(str(summary_lookup.get("dosage_candidate_variants", 0)))}</code></li>
    <li>Gene-disruption candidates: <code>{html.escape(str(summary_lookup.get("gene_disruption_candidate_variants", 0)))}</code></li>
  </ul>

  <h2>Summary Table</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {''.join(html_rows)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="sv_effect_inference.tsv">SV effect inference table</a></li>
    <li><a href="fusion_candidate_events.tsv">Fusion candidate events</a></li>
    <li><a href="dosage_candidate_events.tsv">Dosage candidate events</a></li>
    <li><a href="gene_effect_summary.tsv">Gene effect summary</a></li>
    <li><a href="effect_summary.tsv">Effect summary</a></li>
    <li><a href="effect_inference_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("SV dosage and fusion effect inference complete.")
print(f"Status: {manifest['status']}")
print(f"Structural variants: {len(effect_rows)}")
print(f"Fusion candidates: {len(fusion_rows)}")
print(f"Dosage candidates: {len(dosage_rows)}")
print(f"Outputs written to: {OUTDIR}")

if manifest["status"] == "FAIL":
    raise SystemExit(f"SV effect inference failed. See {ISSUES_OUT}")