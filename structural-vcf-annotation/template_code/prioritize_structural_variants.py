#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("prioritize_structural_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

EFFECT_INPUT = Path("infer_dosage_and_fusion_effects/sv_effect_inference.tsv")
KNOWN_DISEASE_INPUT = Path("add_known_sv_and_disease_gene_annotations/known_disease_annotated_structural_variants.tsv")
SAMPLE_METADATA_CANDIDATES = [
    Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    Path("prepare_sample_metadata/sample_metadata.tsv"),
]
PER_SAMPLE_BURDEN_INPUT = Path("sv_burden_and_class_summary/per_sample_sv_burden.tsv")
CARRIER_VARIANT_INPUT = Path("sv_burden_and_class_summary/carrier_variant_summary.tsv")

PRIORITIZED_OUT = OUTDIR / "prioritized_structural_variants.tsv"
HIGH_PRIORITY_OUT = OUTDIR / "high_priority_structural_variants.tsv"
TOP_CANDIDATES_OUT = OUTDIR / "top_candidate_structural_variants.tsv"
CANDIDATE_GENE_OUT = OUTDIR / "candidate_gene_summary.tsv"
SAMPLE_PRIORITY_OUT = OUTDIR / "sample_priority_summary.tsv"
PRIORITY_CLASS_OUT = OUTDIR / "priority_class_summary.tsv"
SUMMARY_OUT = OUTDIR / "prioritization_summary.tsv"
ISSUES_OUT = OUTDIR / "prioritization_issues.csv"
MANIFEST_OUT = OUTDIR / "prioritization_manifest.json"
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


def normalize_key(value):
    return str(value or "").strip().upper()


def load_sample_metadata():
    for path in SAMPLE_METADATA_CANDIDATES:
        if path.exists():
            fields, rows = read_tsv(path, optional=True)
            if rows:
                sample_col = "sample" if "sample" in fields else fields[0]
                return path, sample_col, rows

    add_issue(
        "WARNING",
        "SAMPLE_METADATA",
        "prepare_sample_metadata",
        "No prepared sample metadata found; phenotype-aware prioritization will be limited."
    )
    return None, "sample", []


def group_value(row):
    for key in [
        "analysis_group",
        "phenotype",
        "affected_status",
        "status",
        "condition",
        "group",
        "sample_type"
    ]:
        value = row.get(key, "").strip()
        if value:
            return value
    return "unassigned"


def is_affected_group(value):
    text = normalize_key(value)
    affected_terms = {
        "AFFECTED",
        "CASE",
        "DISEASE",
        "DISEASED",
        "TUMOR",
        "PATIENT",
        "PROBAND",
        "YES",
        "TRUE"
    }
    unaffected_terms = {
        "UNAFFECTED",
        "CONTROL",
        "NORMAL",
        "HEALTHY",
        "REFERENCE",
        "NO",
        "FALSE"
    }

    if text in affected_terms:
        return True
    if text in unaffected_terms:
        return False
    if "AFFECTED" in text and "UN" not in text:
        return True
    if "CASE" in text or "DISEASE" in text or "TUMOR" in text:
        return True
    if "CONTROL" in text or "NORMAL" in text or "UNAFFECTED" in text:
        return False

    return None


def clinical_class_weight(classes):
    text = ";".join(classes).upper()

    if "PATHOGENIC" in text and "BENIGN" not in text:
        return 7
    if "LIKELY_PATHOGENIC" in text:
        return 6
    if "RISK" in text or "ASSOCIATED" in text:
        return 4
    if "UNCERTAIN" in text or "VUS" in text:
        return 2
    if "BENIGN" in text:
        return -5
    if text:
        return 1
    return 0


def effect_weight(effect):
    effect = normalize_key(effect)

    weights = {
        "FUSION_CANDIDATE": 7,
        "DOSAGE_LOSS_CANDIDATE": 6,
        "COPY_GAIN_CANDIDATE": 6,
        "GENE_DISRUPTION_CANDIDATE": 5,
        "INSERTIONAL_DISRUPTION_CANDIDATE": 5,
        "KNOWN_PATHOGENIC_SV_CANDIDATE": 6,
        "DISEASE_GENE_CONTEXT_CANDIDATE": 4,
        "INTERGENIC_DELETION": 1,
        "INTERGENIC_COPY_GAIN": 1,
        "INTERGENIC_INVERSION": 1,
        "INTERGENIC_INSERTION": 1,
        "INTERGENIC_BREAKEND": 1,
        "UNCLASSIFIED_STRUCTURAL_VARIANT": 0,
    }

    return weights.get(effect, 0)


def confidence_weight(confidence):
    confidence = normalize_key(confidence)
    if confidence == "HIGH":
        return 4
    if confidence == "MODERATE":
        return 2
    if confidence == "LOW":
        return 1
    return 0


def frequency_weight(value):
    freq = as_float(value)

    if freq is None:
        return 1
    if freq <= 0.0001:
        return 4
    if freq <= 0.001:
        return 3
    if freq <= 0.01:
        return 1
    if freq <= 0.05:
        return -1
    return -5


def size_weight(size_class):
    text = normalize_key(size_class)

    if "MEGA" in text or "LARGE" in text:
        return 2
    if "MEDIUM" in text:
        return 1
    return 0


def sample_distribution_weight(carrier_samples, metadata_by_sample):
    if not carrier_samples or not metadata_by_sample:
        return 0, "", "", "sample_metadata_unavailable_or_no_carriers"

    affected = []
    unaffected = []
    unknown = []

    for sample in carrier_samples:
        metadata = metadata_by_sample.get(sample, {})
        group = group_value(metadata)
        status = is_affected_group(group)

        if status is True:
            affected.append(sample)
        elif status is False:
            unaffected.append(sample)
        else:
            unknown.append(sample)

    if affected and not unaffected:
        return 4, unique_join(affected), unique_join(unaffected), "affected_only"
    if affected and unaffected:
        return -1, unique_join(affected), unique_join(unaffected), "affected_and_unaffected"
    if unaffected and not affected:
        return -4, unique_join(affected), unique_join(unaffected), "unaffected_only"
    if unknown:
        return 0, unique_join(affected), unique_join(unaffected), "unknown_carrier_groups"

    return 0, unique_join(affected), unique_join(unaffected), "no_group_information"


def priority_class(score):
    if score >= 20:
        return "high"
    if score >= 12:
        return "moderate"
    if score >= 6:
        return "low"
    return "limited"


def collect_candidate_genes(row):
    genes = []
    for field in [
        "candidate_disease_genes_for_effect",
        "disease_genes",
        "affected_genes_for_effect",
        "breakpoint_genes_for_effect",
        "overlapping_genes",
        "breakpoint_genes"
    ]:
        genes.extend(split_values(row.get(field, "")))
    return list(dict.fromkeys(genes))


effect_fields, effect_rows = read_tsv(
    EFFECT_INPUT,
    required=["variant_id", "svtype", "primary_sv_effect"],
    optional=False
)

known_fields, known_rows = read_tsv(KNOWN_DISEASE_INPUT, optional=True)
burden_fields, burden_rows = read_tsv(PER_SAMPLE_BURDEN_INPUT, optional=True)
carrier_fields, carrier_rows = read_tsv(CARRIER_VARIANT_INPUT, optional=True)

metadata_path, sample_col, metadata_rows = load_sample_metadata()

metadata_by_sample = {}
for row in metadata_rows:
    sample = row.get(sample_col, "").strip()
    if sample:
        metadata_by_sample[sample] = row

if not effect_rows:
    raise SystemExit("No SV effect rows found for prioritization.")

if not burden_rows:
    add_issue(
        "WARNING",
        "SV_BURDEN",
        PER_SAMPLE_BURDEN_INPUT,
        "Per-sample SV burden table was not found; prioritization will not use sample burden summaries."
    )

prioritized_rows = []
gene_records = []
sample_records = []

for row in effect_rows:
    variant_id = first_value(row, ["variant_id", "original_id"])
    carrier_samples = split_values(first_value(row, ["carrier_samples_effect", "carrier_samples"]))
    clinical_classes = split_values(row.get("known_sv_clinical_classes", ""))
    effect_score = as_float(row.get("effect_score"), 0)

    sample_weight, affected_carriers, unaffected_carriers, segregation_label = sample_distribution_weight(
        carrier_samples,
        metadata_by_sample
    )

    score_components = {
        "effect": effect_weight(row.get("primary_sv_effect")),
        "effect_confidence": confidence_weight(row.get("effect_confidence")),
        "effect_score_scaled": min(int(round(effect_score / 2.0)), 6),
        "clinical_annotation": clinical_class_weight(clinical_classes),
        "disease_gene": 5 if as_int(row.get("disease_gene_match_count")) > 0 else 0,
        "known_sv": 2 if as_int(row.get("known_sv_match_count")) > 0 else 0,
        "population_frequency": frequency_weight(row.get("max_known_population_frequency")),
        "size": size_weight(row.get("size_class")),
        "sample_distribution": sample_weight,
        "fusion": 4 if yes(row.get("fusion_candidate")) else 0,
        "dosage": 3 if yes(row.get("dosage_candidate")) else 0,
        "gene_disruption": 3 if yes(row.get("gene_disruption_candidate")) else 0,
        "repeat_penalty": -1 if yes(row.get("repeat_overlap")) else 0,
        "segmental_duplication_penalty": -1 if yes(row.get("segmental_duplication_overlap")) else 0,
    }

    total_score = sum(score_components.values())
    total_score = max(total_score, 0)
    priority = priority_class(total_score)

    genes = collect_candidate_genes(row)

    rationale_parts = []
    if row.get("primary_sv_effect"):
        rationale_parts.append(row["primary_sv_effect"])
    if row.get("effect_confidence"):
        rationale_parts.append("effect confidence: " + row["effect_confidence"])
    if clinical_classes:
        rationale_parts.append("clinical class: " + unique_join(clinical_classes))
    if as_int(row.get("disease_gene_match_count")) > 0:
        rationale_parts.append("disease gene: " + unique_join(split_values(row.get("disease_genes", ""))))
    if segregation_label:
        rationale_parts.append("carrier distribution: " + segregation_label)
    if row.get("max_known_population_frequency"):
        rationale_parts.append("known population frequency: " + row["max_known_population_frequency"])

    prioritized = dict(row)
    prioritized.update({
        "priority_score": total_score,
        "priority_class": priority,
        "affected_carrier_samples": affected_carriers,
        "unaffected_carrier_samples": unaffected_carriers,
        "carrier_distribution": segregation_label,
        "candidate_genes": unique_join(genes),
        "priority_score_components": json.dumps(score_components, sort_keys=True),
        "priority_rationale": "; ".join(rationale_parts)
    })

    prioritized_rows.append(prioritized)

    for gene in genes:
        gene_records.append({
            "gene": gene,
            "variant_id": variant_id,
            "svtype": row.get("svtype", ""),
            "primary_sv_effect": row.get("primary_sv_effect", ""),
            "priority_class": priority,
            "priority_score": total_score,
            "is_disease_gene": "yes" if normalize_key(gene) in {
                normalize_key(x) for x in split_values(row.get("disease_genes", ""))
            } else "no",
            "carrier_samples": unique_join(carrier_samples)
        })

    for sample in carrier_samples:
        sample_records.append({
            "sample": sample,
            "variant_id": variant_id,
            "svtype": row.get("svtype", ""),
            "primary_sv_effect": row.get("primary_sv_effect", ""),
            "priority_class": priority,
            "priority_score": total_score,
            "candidate_genes": unique_join(genes)
        })

prioritized_rows.sort(
    key=lambda row: (
        -as_float(row.get("priority_score"), 0),
        row.get("priority_class", ""),
        row.get("variant_id", "")
    )
)

ranked_rows = []
for rank, row in enumerate(prioritized_rows, start=1):
    ranked = dict(row)
    ranked["priority_rank"] = rank
    ranked_rows.append(ranked)

high_priority_rows = [
    row for row in ranked_rows
    if row.get("priority_class") in {"high", "moderate"}
]

top_candidate_rows = ranked_rows[:25]

gene_summary = {}
for record in gene_records:
    gene = record["gene"]
    if gene not in gene_summary:
        gene_summary[gene] = {
            "gene": gene,
            "variant_count": 0,
            "high_priority_variant_count": 0,
            "moderate_priority_variant_count": 0,
            "max_priority_score": 0,
            "is_disease_gene": "no",
            "svtypes": set(),
            "effects": set(),
            "variant_ids": set(),
            "carrier_samples": set()
        }

    entry = gene_summary[gene]
    entry["variant_count"] += 1
    entry["max_priority_score"] = max(entry["max_priority_score"], as_float(record["priority_score"], 0))
    entry["svtypes"].add(record["svtype"])
    entry["effects"].add(record["primary_sv_effect"])
    entry["variant_ids"].add(record["variant_id"])

    for sample in split_values(record["carrier_samples"]):
        entry["carrier_samples"].add(sample)

    if record["priority_class"] == "high":
        entry["high_priority_variant_count"] += 1
    if record["priority_class"] == "moderate":
        entry["moderate_priority_variant_count"] += 1
    if record["is_disease_gene"] == "yes":
        entry["is_disease_gene"] = "yes"

candidate_gene_rows = []
for gene, entry in gene_summary.items():
    candidate_gene_rows.append({
        "gene": gene,
        "variant_count": entry["variant_count"],
        "high_priority_variant_count": entry["high_priority_variant_count"],
        "moderate_priority_variant_count": entry["moderate_priority_variant_count"],
        "max_priority_score": entry["max_priority_score"],
        "is_disease_gene": entry["is_disease_gene"],
        "svtypes": unique_join(sorted(entry["svtypes"])),
        "effects": unique_join(sorted(entry["effects"])),
        "variant_ids": unique_join(sorted(entry["variant_ids"])),
        "carrier_samples": unique_join(sorted(entry["carrier_samples"]))
    })

candidate_gene_rows.sort(
    key=lambda row: (
        -as_float(row["max_priority_score"], 0),
        -as_int(row["high_priority_variant_count"]),
        row["gene"]
    )
)

sample_summary = {}
for record in sample_records:
    sample = record["sample"]
    if sample not in sample_summary:
        sample_summary[sample] = {
            "sample": sample,
            "group": group_value(metadata_by_sample.get(sample, {})),
            "prioritized_variant_count": 0,
            "high_priority_variant_count": 0,
            "moderate_priority_variant_count": 0,
            "max_priority_score": 0,
            "candidate_genes": set(),
            "variant_ids": set()
        }

    entry = sample_summary[sample]
    entry["prioritized_variant_count"] += 1
    entry["max_priority_score"] = max(entry["max_priority_score"], as_float(record["priority_score"], 0))
    entry["variant_ids"].add(record["variant_id"])

    for gene in split_values(record["candidate_genes"]):
        entry["candidate_genes"].add(gene)

    if record["priority_class"] == "high":
        entry["high_priority_variant_count"] += 1
    if record["priority_class"] == "moderate":
        entry["moderate_priority_variant_count"] += 1

sample_summary_rows = []
for sample, entry in sorted(sample_summary.items()):
    sample_summary_rows.append({
        "sample": sample,
        "group": entry["group"],
        "prioritized_variant_count": entry["prioritized_variant_count"],
        "high_priority_variant_count": entry["high_priority_variant_count"],
        "moderate_priority_variant_count": entry["moderate_priority_variant_count"],
        "max_priority_score": entry["max_priority_score"],
        "candidate_genes": unique_join(sorted(entry["candidate_genes"])),
        "variant_ids": unique_join(sorted(entry["variant_ids"]))
    })

priority_counter = Counter(row["priority_class"] for row in ranked_rows)
effect_counter = Counter(row.get("primary_sv_effect", "unknown") for row in ranked_rows)
svtype_counter = Counter(row.get("svtype", "unknown") for row in ranked_rows)

priority_class_rows = []
for priority, count in sorted(priority_counter.items()):
    priority_class_rows.append({
        "summary_type": "priority_class",
        "category": priority,
        "variant_count": count
    })

for effect, count in sorted(effect_counter.items()):
    priority_class_rows.append({
        "summary_type": "primary_sv_effect",
        "category": effect,
        "variant_count": count
    })

for svtype, count in sorted(svtype_counter.items()):
    priority_class_rows.append({
        "summary_type": "svtype",
        "category": svtype,
        "variant_count": count
    })

summary_rows = [
    {"metric": "structural_variants_prioritized", "value": len(ranked_rows)},
    {"metric": "high_priority_variants", "value": priority_counter.get("high", 0)},
    {"metric": "moderate_priority_variants", "value": priority_counter.get("moderate", 0)},
    {"metric": "low_priority_variants", "value": priority_counter.get("low", 0)},
    {"metric": "limited_priority_variants", "value": priority_counter.get("limited", 0)},
    {"metric": "candidate_genes", "value": len(candidate_gene_rows)},
    {
        "metric": "disease_candidate_genes",
        "value": sum(1 for row in candidate_gene_rows if row["is_disease_gene"] == "yes")
    },
    {"metric": "samples_with_prioritized_variants", "value": len(sample_summary_rows)}
]

priority_extra_fields = [
    "priority_rank",
    "priority_score",
    "priority_class",
    "affected_carrier_samples",
    "unaffected_carrier_samples",
    "carrier_distribution",
    "candidate_genes",
    "priority_score_components",
    "priority_rationale"
]

priority_fields = priority_extra_fields + [
    field for field in (effect_fields or list(ranked_rows[0].keys()))
    if field not in priority_extra_fields
]

write_tsv(PRIORITIZED_OUT, ranked_rows, priority_fields)
write_tsv(HIGH_PRIORITY_OUT, high_priority_rows, priority_fields)
write_tsv(TOP_CANDIDATES_OUT, top_candidate_rows, priority_fields)

write_tsv(
    CANDIDATE_GENE_OUT,
    candidate_gene_rows,
    [
        "gene",
        "variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "max_priority_score",
        "is_disease_gene",
        "svtypes",
        "effects",
        "variant_ids",
        "carrier_samples"
    ]
)

write_tsv(
    SAMPLE_PRIORITY_OUT,
    sample_summary_rows,
    [
        "sample",
        "group",
        "prioritized_variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "max_priority_score",
        "candidate_genes",
        "variant_ids"
    ]
)

write_tsv(PRIORITY_CLASS_OUT, priority_class_rows, ["summary_type", "category", "variant_count"])
write_tsv(SUMMARY_OUT, summary_rows, ["metric", "value"])
write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": "PASS" if not any(row["severity"] == "ERROR" for row in issues) else "FAIL",
    "inputs": {
        "effect_inference": str(EFFECT_INPUT),
        "known_disease_annotations": str(KNOWN_DISEASE_INPUT),
        "sample_metadata": str(metadata_path) if metadata_path else "",
        "per_sample_burden": str(PER_SAMPLE_BURDEN_INPUT),
        "carrier_variant_summary": str(CARRIER_VARIANT_INPUT)
    },
    "outputs": {
        "prioritized_structural_variants": str(PRIORITIZED_OUT),
        "high_priority_structural_variants": str(HIGH_PRIORITY_OUT),
        "top_candidate_structural_variants": str(TOP_CANDIDATES_OUT),
        "candidate_gene_summary": str(CANDIDATE_GENE_OUT),
        "sample_priority_summary": str(SAMPLE_PRIORITY_OUT),
        "priority_class_summary": str(PRIORITY_CLASS_OUT),
        "prioritization_summary": str(SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

top_rows_html = []
for row in top_candidate_rows[:10]:
    top_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row.get('priority_rank', '')))}</td>"
        f"<td>{html.escape(str(row.get('variant_id', '')))}</td>"
        f"<td>{html.escape(str(row.get('svtype', '')))}</td>"
        f"<td>{html.escape(str(row.get('primary_sv_effect', '')))}</td>"
        f"<td>{html.escape(str(row.get('priority_score', '')))}</td>"
        f"<td>{html.escape(str(row.get('priority_class', '')))}</td>"
        f"<td>{html.escape(str(row.get('candidate_genes', '')))}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Prioritized structural variants</title>
</head>
<body>
  <h1>Prioritized structural variants</h1>
  <p>This node ranks structural variants using predicted effect, clinical annotations, disease-gene context, population frequency, and carrier distribution.</p>

  <h2>Key Results</h2>
  <ul>
    <li>Prioritized structural variants: <code>{html.escape(str(summary_lookup.get("structural_variants_prioritized", 0)))}</code></li>
    <li>High-priority variants: <code>{html.escape(str(summary_lookup.get("high_priority_variants", 0)))}</code></li>
    <li>Moderate-priority variants: <code>{html.escape(str(summary_lookup.get("moderate_priority_variants", 0)))}</code></li>
    <li>Candidate genes: <code>{html.escape(str(summary_lookup.get("candidate_genes", 0)))}</code></li>
  </ul>

  <h2>Top Candidates</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Rank</th>
        <th>Variant</th>
        <th>SV type</th>
        <th>Effect</th>
        <th>Score</th>
        <th>Priority</th>
        <th>Candidate genes</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_rows_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="prioritized_structural_variants.tsv">Prioritized structural variants</a></li>
    <li><a href="high_priority_structural_variants.tsv">High-priority structural variants</a></li>
    <li><a href="top_candidate_structural_variants.tsv">Top candidate structural variants</a></li>
    <li><a href="candidate_gene_summary.tsv">Candidate gene summary</a></li>
    <li><a href="sample_priority_summary.tsv">Sample priority summary</a></li>
    <li><a href="priority_class_summary.tsv">Priority class summary</a></li>
    <li><a href="prioritization_summary.tsv">Prioritization summary</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("Structural variant prioritization complete.")
print(f"Status: {manifest['status']}")
print(f"Prioritized variants: {len(ranked_rows)}")
print(f"High-priority variants: {priority_counter.get('high', 0)}")
print(f"Moderate-priority variants: {priority_counter.get('moderate', 0)}")
print(f"Outputs written to: {OUTDIR}")

if manifest["status"] == "FAIL":
    raise SystemExit(f"Structural variant prioritization failed. See {ISSUES_OUT}")