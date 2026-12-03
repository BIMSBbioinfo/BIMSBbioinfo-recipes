#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("add_known_variant_annotations")
OUTDIR.mkdir(parents=True, exist_ok=True)

CONSEQUENCE_MANIFEST = Path("annotate_variant_consequences/consequence_annotation_manifest.json")
PRIMARY_CONSEQUENCES = Path("annotate_variant_consequences/primary_variant_consequences.tsv")
RESOURCE_MANIFEST = Path("check_annotation_resources/annotation_resource_manifest.json")
KNOWN_VARIANTS = Path("check_annotation_resources/known_variants_clean.tsv")
PRIORITY_GENES = Path("check_annotation_resources/priority_genes_clean.tsv")


CLINICAL_PRIORITY = {
    "pathogenic": 1,
    "likely_pathogenic": 2,
    "uncertain_significance": 3,
    "vus": 3,
    "conflicting_interpretations": 4,
    "likely_benign": 5,
    "benign": 6,
    "": 9,
}


def read_json(path):
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def to_float(value, default=None):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except Exception:
        return default


def norm_text(value):
    return str(value or "").strip()


def variant_key(row):
    return (
        norm_text(row.get("chrom")),
        norm_text(row.get("pos")),
        norm_text(row.get("ref")).upper(),
        norm_text(row.get("alt")).upper()
    )


def clinical_rank(value):
    value = norm_text(value).lower()
    return CLINICAL_PRIORITY.get(value, 8)


def is_clinically_relevant(value):
    value = norm_text(value).lower()
    return value in {
        "pathogenic",
        "likely_pathogenic",
        "uncertain_significance",
        "vus",
        "conflicting_interpretations"
    }


def is_rare(population_af, max_af):
    af = to_float(population_af)
    if af is None:
        return "unknown"
    if af <= max_af:
        return "yes"
    return "no"


def get_priority_max_af():
    input_json = Path("input.json")
    if not input_json.exists():
        return 0.01

    try:
        with input_json.open("r", encoding="utf-8") as fh:
            inputs = json.load(fh)

        value = inputs.get("PRIORITY_MAX_AF", 0.01)
        if isinstance(value, dict):
            for nested_key in ("value", "path", "input", "default"):
                if nested_key in value:
                    value = value[nested_key]
                    break

        return float(value)
    except Exception:
        return 0.01


consequence_manifest = read_json(CONSEQUENCE_MANIFEST)
resource_manifest = read_json(RESOURCE_MANIFEST)

if consequence_manifest.get("status") == "ERROR":
    raise SystemExit("Annotate Variant Consequences reported ERROR. Fix that node before known-variant annotation.")

if resource_manifest.get("status") == "ERROR":
    raise SystemExit("Check Annotation Resources reported ERROR. Fix that node before known-variant annotation.")

if not PRIMARY_CONSEQUENCES.exists():
    raise SystemExit(f"Primary consequence table does not exist: {PRIMARY_CONSEQUENCES}")

variants = read_tsv(PRIMARY_CONSEQUENCES)
known_variants = read_tsv(KNOWN_VARIANTS)
priority_genes = read_tsv(PRIORITY_GENES)

priority_max_af = get_priority_max_af()

known_by_key = {}

for row in known_variants:
    key = variant_key(row)
    known_by_key.setdefault(key, []).append(row)

priority_by_gene_id = {}
priority_by_gene_name = {}

for row in priority_genes:
    gene_id = norm_text(row.get("gene_id"))
    gene_name = norm_text(row.get("gene_name"))

    if gene_id:
        priority_by_gene_id[gene_id] = row

    if gene_name:
        priority_by_gene_name[gene_name] = row

annotated_rows = []

for row in variants:
    out = dict(row)
    key = variant_key(row)
    known_hits = known_by_key.get(key, [])

    if known_hits:
        known_hits_sorted = sorted(
            known_hits,
            key=lambda hit: (
                clinical_rank(hit.get("clinvar_significance")),
                to_float(hit.get("population_af"), 999.0),
                norm_text(hit.get("dbsnp_id"))
            )
        )

        best_known = known_hits_sorted[0]

        dbsnp_ids = sorted({
            norm_text(hit.get("dbsnp_id"))
            for hit in known_hits
            if norm_text(hit.get("dbsnp_id"))
        })

        clinical_labels = sorted({
            norm_text(hit.get("clinvar_significance"))
            for hit in known_hits
            if norm_text(hit.get("clinvar_significance"))
        })

        population_afs = [
            to_float(hit.get("population_af"))
            for hit in known_hits
            if to_float(hit.get("population_af")) is not None
        ]

        min_population_af = min(population_afs) if population_afs else ""

        out["known_variant_match"] = "yes"
        out["dbsnp_id"] = ",".join(dbsnp_ids)
        out["clinvar_significance"] = norm_text(best_known.get("clinvar_significance"))
        out["all_clinical_significance_labels"] = ",".join(clinical_labels)
        out["population_af"] = str(min_population_af) if min_population_af != "" else ""
        out["known_variant_evidence_source"] = norm_text(best_known.get("evidence_source"))
        out["known_variant_notes"] = norm_text(best_known.get("notes"))
        out["known_variant_record_count"] = len(known_hits)
    else:
        out["known_variant_match"] = "no"
        out["dbsnp_id"] = ""
        out["clinvar_significance"] = ""
        out["all_clinical_significance_labels"] = ""
        out["population_af"] = ""
        out["known_variant_evidence_source"] = ""
        out["known_variant_notes"] = ""
        out["known_variant_record_count"] = 0

    gene_ids = [
        item.strip()
        for item in norm_text(row.get("all_gene_ids") or row.get("gene_id")).split(",")
        if item.strip()
    ]

    gene_names = [
        item.strip()
        for item in norm_text(row.get("all_gene_names") or row.get("gene_name")).split(",")
        if item.strip()
    ]

    priority_hits = []

    for gene_id in gene_ids:
        if gene_id in priority_by_gene_id:
            priority_hits.append(priority_by_gene_id[gene_id])

    for gene_name in gene_names:
        if gene_name in priority_by_gene_name:
            priority_hits.append(priority_by_gene_name[gene_name])

    dedup_priority = {}
    for hit in priority_hits:
        key_hit = (
            norm_text(hit.get("gene_id")),
            norm_text(hit.get("gene_name"))
        )
        dedup_priority[key_hit] = hit

    priority_hits = list(dedup_priority.values())

    if priority_hits:
        out["priority_gene_match"] = "yes"
        out["priority_gene_ids"] = ",".join(sorted({
            norm_text(hit.get("gene_id"))
            for hit in priority_hits
            if norm_text(hit.get("gene_id"))
        }))
        out["priority_gene_names"] = ",".join(sorted({
            norm_text(hit.get("gene_name"))
            for hit in priority_hits
            if norm_text(hit.get("gene_name"))
        }))
        out["priority_gene_categories"] = ",".join(sorted({
            norm_text(hit.get("category"))
            for hit in priority_hits
            if norm_text(hit.get("category"))
        }))
        out["priority_gene_reasons"] = " | ".join([
            norm_text(hit.get("priority_reason"))
            for hit in priority_hits
            if norm_text(hit.get("priority_reason"))
        ])
    else:
        out["priority_gene_match"] = "no"
        out["priority_gene_ids"] = ""
        out["priority_gene_names"] = ""
        out["priority_gene_categories"] = ""
        out["priority_gene_reasons"] = ""

    out["rare_by_population_af"] = is_rare(out.get("population_af"), priority_max_af)
    out["clinically_relevant"] = "yes" if is_clinically_relevant(out.get("clinvar_significance")) else "no"

    annotation_flags = []

    if out["known_variant_match"] == "yes":
        annotation_flags.append("known_variant")
    if out["clinically_relevant"] == "yes":
        annotation_flags.append("clinically_relevant")
    if out["rare_by_population_af"] == "yes":
        annotation_flags.append("rare")
    if out["priority_gene_match"] == "yes":
        annotation_flags.append("priority_gene")
    if norm_text(out.get("primary_impact")) in {"HIGH", "MODERATE"}:
        annotation_flags.append("coding_or_high_impact")

    out["annotation_flags"] = ",".join(annotation_flags)

    annotated_rows.append(out)

base_fields = list(variants[0].keys()) if variants else []

added_fields = [
    "known_variant_match",
    "dbsnp_id",
    "clinvar_significance",
    "all_clinical_significance_labels",
    "population_af",
    "known_variant_evidence_source",
    "known_variant_notes",
    "known_variant_record_count",
    "priority_gene_match",
    "priority_gene_ids",
    "priority_gene_names",
    "priority_gene_categories",
    "priority_gene_reasons",
    "rare_by_population_af",
    "clinically_relevant",
    "annotation_flags"
]

fieldnames = base_fields + [field for field in added_fields if field not in base_fields]

write_tsv(
    OUTDIR / "known_annotated_variants.tsv",
    annotated_rows,
    fieldnames
)

clinical_summary_counts = {}

for row in annotated_rows:
    label = norm_text(row.get("clinvar_significance")) or "not_in_known_database"
    clinical_summary_counts[label] = clinical_summary_counts.get(label, 0) + 1

clinical_summary = [
    {
        "clinvar_significance": label,
        "variant_count": count
    }
    for label, count in sorted(
        clinical_summary_counts.items(),
        key=lambda item: (clinical_rank(item[0]), item[0])
    )
]

write_tsv(
    OUTDIR / "clinical_significance_summary.tsv",
    clinical_summary,
    ["clinvar_significance", "variant_count"]
)

known_status_summary = [
    {
        "known_variant_match": status,
        "variant_count": sum(1 for row in annotated_rows if row.get("known_variant_match") == status)
    }
    for status in ["yes", "no"]
]

write_tsv(
    OUTDIR / "known_variant_match_summary.tsv",
    known_status_summary,
    ["known_variant_match", "variant_count"]
)

priority_gene_summary_counts = {}

for row in annotated_rows:
    names = norm_text(row.get("priority_gene_names"))
    if not names:
        continue

    for gene_name in names.split(","):
        gene_name = gene_name.strip()
        if gene_name:
            priority_gene_summary_counts[gene_name] = priority_gene_summary_counts.get(gene_name, 0) + 1

priority_gene_summary = [
    {
        "priority_gene_name": gene_name,
        "variant_count": count
    }
    for gene_name, count in sorted(
        priority_gene_summary_counts.items(),
        key=lambda item: (-item[1], item[0])
    )
]

write_tsv(
    OUTDIR / "priority_gene_variant_summary.tsv",
    priority_gene_summary,
    ["priority_gene_name", "variant_count"]
)

rare_summary_counts = {}

for row in annotated_rows:
    status = norm_text(row.get("rare_by_population_af")) or "unknown"
    rare_summary_counts[status] = rare_summary_counts.get(status, 0) + 1

rare_summary = [
    {
        "rare_by_population_af": status,
        "variant_count": count
    }
    for status, count in sorted(rare_summary_counts.items())
]

write_tsv(
    OUTDIR / "population_frequency_summary.tsv",
    rare_summary,
    ["rare_by_population_af", "variant_count"]
)

summary_rows = [
    {"metric": "input_variants", "value": len(variants)},
    {"metric": "known_variant_records", "value": len(known_variants)},
    {"metric": "priority_genes", "value": len(priority_genes)},
    {"metric": "known_variant_matches", "value": sum(1 for row in annotated_rows if row.get("known_variant_match") == "yes")},
    {"metric": "clinically_relevant_variants", "value": sum(1 for row in annotated_rows if row.get("clinically_relevant") == "yes")},
    {"metric": "priority_gene_variants", "value": sum(1 for row in annotated_rows if row.get("priority_gene_match") == "yes")},
    {"metric": "rare_known_variants", "value": sum(1 for row in annotated_rows if row.get("rare_by_population_af") == "yes")},
    {"metric": "priority_max_af", "value": priority_max_af}
]

write_tsv(
    OUTDIR / "known_annotation_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

manifest = {
    "status": "PASS",
    "parameters": {
        "priority_max_af": priority_max_af
    },
    "inputs": {
        "primary_consequences": str(PRIMARY_CONSEQUENCES),
        "known_variants": str(KNOWN_VARIANTS) if KNOWN_VARIANTS.exists() else None,
        "priority_genes": str(PRIORITY_GENES) if PRIORITY_GENES.exists() else None,
        "consequence_manifest": str(CONSEQUENCE_MANIFEST) if CONSEQUENCE_MANIFEST.exists() else None,
        "resource_manifest": str(RESOURCE_MANIFEST) if RESOURCE_MANIFEST.exists() else None
    },
    "counts": {
        "input_variants": len(variants),
        "known_variant_records": len(known_variants),
        "priority_genes": len(priority_genes),
        "known_variant_matches": sum(1 for row in annotated_rows if row.get("known_variant_match") == "yes"),
        "clinically_relevant_variants": sum(1 for row in annotated_rows if row.get("clinically_relevant") == "yes"),
        "priority_gene_variants": sum(1 for row in annotated_rows if row.get("priority_gene_match") == "yes"),
        "rare_known_variants": sum(1 for row in annotated_rows if row.get("rare_by_population_af") == "yes")
    },
    "outputs": {
        "known_annotated_variants": str(OUTDIR / "known_annotated_variants.tsv"),
        "clinical_significance_summary": str(OUTDIR / "clinical_significance_summary.tsv"),
        "known_variant_match_summary": str(OUTDIR / "known_variant_match_summary.tsv"),
        "priority_gene_variant_summary": str(OUTDIR / "priority_gene_variant_summary.tsv"),
        "population_frequency_summary": str(OUTDIR / "population_frequency_summary.tsv"),
        "known_annotation_summary": str(OUTDIR / "known_annotation_summary.tsv")
    }
}

with (OUTDIR / "known_annotation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Known variant annotation complete.")
print(f"Input variants: {len(variants)}")
print(f"Known variant matches: {manifest['counts']['known_variant_matches']}")
print(f"Clinically relevant variants: {manifest['counts']['clinically_relevant_variants']}")
print(f"Priority-gene variants: {manifest['counts']['priority_gene_variants']}")
print(f"Outputs written to: {OUTDIR}")