#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("gene_and_pathway_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

PRIORITIZED_VARIANTS = Path("prioritize_structural_variants/prioritized_structural_variants.tsv")
HIGH_PRIORITY_VARIANTS = Path("prioritize_structural_variants/high_priority_structural_variants.tsv")
PRIORITY_GENE_SUMMARY = Path("prioritize_structural_variants/candidate_gene_summary.tsv")

GENE_SET_MEMBERSHIPS = Path("check_structural_annotation_resources/gene_set_memberships.tsv")
GENE_SETS = Path("check_structural_annotation_resources/gene_sets.tsv")
DISEASE_GENES = Path("check_structural_annotation_resources/disease_genes.tsv")
GMT_FALLBACK = Path("input/reference/gene_sets.gmt")

GENE_VARIANT_SUMMARY_OUT = OUTDIR / "gene_variant_summary.tsv"
HIGH_PRIORITY_GENE_SUMMARY_OUT = OUTDIR / "high_priority_gene_summary.tsv"
CANDIDATE_GENE_PATHWAY_SUMMARY_OUT = OUTDIR / "candidate_gene_pathway_summary.tsv"
PATHWAY_MEMBERSHIP_OUT = OUTDIR / "pathway_variant_memberships.tsv"
PATHWAY_ENRICHMENT_OUT = OUTDIR / "pathway_enrichment_summary.tsv"
DISEASE_GENE_SUMMARY_OUT = OUTDIR / "disease_gene_pathway_summary.tsv"
SUMMARY_OUT = OUTDIR / "gene_and_pathway_summary.tsv"
ISSUES_OUT = OUTDIR / "gene_and_pathway_issues.csv"
MANIFEST_OUT = OUTDIR / "gene_and_pathway_manifest.json"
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
        fields = reader.fieldnames or []

        if required:
            missing = [field for field in required if field not in fields]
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

    return fields, rows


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


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def first_value(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in (None, ""):
            return str(value).strip()
    return default


def as_float(value, default=0.0):
    try:
        text = str(value).strip()
        if text == "" or text.upper() in {"NA", "NAN", "."}:
            return default
        return float(text)
    except Exception:
        return default


def as_int(value, default=0):
    return int(round(as_float(value, default)))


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


def normalize_gene(value):
    return str(value or "").strip().upper()


def is_high_or_moderate(row):
    return row.get("priority_class", "") in {"high", "moderate"}


def is_high(row):
    return row.get("priority_class", "") == "high"


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def logsumexp(values):
    values = [value for value in values if math.isfinite(value)]
    if not values:
        return float("-inf")
    m = max(values)
    return m + math.log(sum(math.exp(value - m) for value in values))


def hypergeom_sf(k, K, N, n):
    if N <= 0 or K <= 0 or n <= 0 or k <= 0:
        return 1.0

    max_i = min(K, n)
    denom = log_choose(N, n)
    terms = []

    for i in range(k, max_i + 1):
        terms.append(log_choose(K, i) + log_choose(N - K, n - i) - denom)

    log_p = logsumexp(terms)
    if not math.isfinite(log_p):
        return 1.0

    return min(1.0, max(0.0, math.exp(log_p)))


def benjamini_hochberg(rows, p_key, out_key):
    valid = []
    for i, row in enumerate(rows):
        p = as_float(row.get(p_key), default=None)
        if p is not None:
            valid.append((i, p))

    valid.sort(key=lambda item: item[1])
    m = len(valid)
    adjusted = [1.0] * len(rows)
    running = 1.0

    for rank_from_end, (idx, p) in enumerate(reversed(valid), start=1):
        rank = m - rank_from_end + 1
        adj = min(running, p * m / rank)
        running = adj
        adjusted[idx] = min(1.0, max(0.0, adj))

    for i, row in enumerate(rows):
        row[out_key] = adjusted[i]


def parse_gmt(path):
    memberships = []
    if not path.exists():
        return memberships

    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                add_issue(
                    "WARNING",
                    "GENE_SETS",
                    f"{path}:{line_number}",
                    "GMT row has fewer than three columns."
                )
                continue

            gene_set = parts[0].strip()
            description = parts[1].strip()
            genes = [gene.strip() for gene in parts[2:] if gene.strip()]

            for gene in genes:
                memberships.append({
                    "gene_set": gene_set,
                    "description": description,
                    "gene": gene,
                    "present_in_gene_annotation": "",
                    "present_in_disease_gene_table": ""
                })

    return memberships


def load_gene_set_memberships():
    fields, rows = read_tsv(GENE_SET_MEMBERSHIPS, optional=True)

    if rows:
        required = {"gene_set", "gene"}
        if not required.issubset(set(fields)):
            add_issue(
                "WARNING",
                "GENE_SET_MEMBERSHIPS",
                GENE_SET_MEMBERSHIPS,
                "Membership table lacks gene_set/gene columns; trying GMT fallback."
            )
        else:
            return rows

    rows = parse_gmt(GMT_FALLBACK)
    if rows:
        return rows

    add_issue(
        "WARNING",
        "GENE_SETS",
        GENE_SET_MEMBERSHIPS,
        "No usable gene-set membership table found."
    )
    return []


def collect_variant_genes(row):
    genes = []

    for field in [
        "candidate_genes",
        "candidate_disease_genes_for_effect",
        "disease_genes",
        "affected_genes_for_effect",
        "breakpoint_genes_for_effect",
        "overlapping_genes",
        "breakpoint_genes"
    ]:
        genes.extend(split_values(row.get(field, "")))

    return list(dict.fromkeys(genes))


priority_fields, priority_rows = read_tsv(
    PRIORITIZED_VARIANTS,
    required=["variant_id", "priority_score", "priority_class"],
    optional=False
)

high_fields, high_rows = read_tsv(HIGH_PRIORITY_VARIANTS, optional=True)
priority_gene_fields, priority_gene_rows = read_tsv(PRIORITY_GENE_SUMMARY, optional=True)
disease_fields, disease_rows = read_tsv(DISEASE_GENES, optional=True)

memberships = load_gene_set_memberships()

if not priority_rows:
    raise SystemExit("No prioritized structural variants found.")

disease_by_gene = {}
for row in disease_rows:
    gene = first_value(row, ["gene", "gene_name", "symbol"])
    if gene:
        disease_by_gene[normalize_gene(gene)] = row

pathway_to_genes = defaultdict(set)
pathway_description = {}

for row in memberships:
    gene_set = row.get("gene_set", "").strip()
    gene = row.get("gene", "").strip()
    description = row.get("description", "").strip()

    if not gene_set or not gene:
        continue

    pathway_to_genes[gene_set].add(normalize_gene(gene))
    if description and gene_set not in pathway_description:
        pathway_description[gene_set] = description

gene_to_pathways = defaultdict(set)
for pathway, genes in pathway_to_genes.items():
    for gene in genes:
        gene_to_pathways[gene].add(pathway)

gene_summary = {}
pathway_variant_memberships = []
candidate_gene_set = set()
high_priority_gene_set = set()

for row in priority_rows:
    variant_id = row.get("variant_id", "")
    genes = collect_variant_genes(row)
    priority_class = row.get("priority_class", "")
    priority_score = as_float(row.get("priority_score"), 0)

    for gene in genes:
        gene_key = normalize_gene(gene)
        candidate_gene_set.add(gene_key)

        if is_high_or_moderate(row):
            high_priority_gene_set.add(gene_key)

        if gene_key not in gene_summary:
            disease_row = disease_by_gene.get(gene_key, {})
            gene_summary[gene_key] = {
                "gene": gene,
                "variant_count": 0,
                "high_priority_variant_count": 0,
                "moderate_priority_variant_count": 0,
                "low_priority_variant_count": 0,
                "limited_priority_variant_count": 0,
                "max_priority_score": 0,
                "priority_classes": set(),
                "svtypes": set(),
                "effects": set(),
                "variant_ids": set(),
                "carrier_samples": set(),
                "is_disease_gene": "yes" if disease_row else "no",
                "disease_category": first_value(disease_row, ["category"]),
                "disease_area": first_value(disease_row, ["disease_area", "disease"]),
                "evidence_level": first_value(disease_row, ["evidence_level", "evidence"]),
                "pathways": set()
            }

        entry = gene_summary[gene_key]
        entry["variant_count"] += 1
        entry["max_priority_score"] = max(entry["max_priority_score"], priority_score)
        entry["priority_classes"].add(priority_class)
        entry["svtypes"].add(row.get("svtype", ""))
        entry["effects"].add(row.get("primary_sv_effect", ""))
        entry["variant_ids"].add(variant_id)

        for sample in split_values(first_value(row, ["carrier_samples_effect", "carrier_samples"])):
            entry["carrier_samples"].add(sample)

        if priority_class == "high":
            entry["high_priority_variant_count"] += 1
        elif priority_class == "moderate":
            entry["moderate_priority_variant_count"] += 1
        elif priority_class == "low":
            entry["low_priority_variant_count"] += 1
        elif priority_class == "limited":
            entry["limited_priority_variant_count"] += 1

        for pathway in gene_to_pathways.get(gene_key, set()):
            entry["pathways"].add(pathway)
            pathway_variant_memberships.append({
                "gene_set": pathway,
                "description": pathway_description.get(pathway, ""),
                "gene": gene,
                "variant_id": variant_id,
                "svtype": row.get("svtype", ""),
                "primary_sv_effect": row.get("primary_sv_effect", ""),
                "priority_class": priority_class,
                "priority_score": priority_score,
                "carrier_samples": first_value(row, ["carrier_samples_effect", "carrier_samples"]),
                "candidate_gene_is_disease_gene": entry["is_disease_gene"]
            })

gene_variant_rows = []
candidate_gene_pathway_rows = []

for gene_key, entry in gene_summary.items():
    pathway_names = sorted(entry["pathways"])
    row = {
        "gene": entry["gene"],
        "variant_count": entry["variant_count"],
        "high_priority_variant_count": entry["high_priority_variant_count"],
        "moderate_priority_variant_count": entry["moderate_priority_variant_count"],
        "low_priority_variant_count": entry["low_priority_variant_count"],
        "limited_priority_variant_count": entry["limited_priority_variant_count"],
        "max_priority_score": entry["max_priority_score"],
        "is_disease_gene": entry["is_disease_gene"],
        "disease_category": entry["disease_category"],
        "disease_area": entry["disease_area"],
        "evidence_level": entry["evidence_level"],
        "priority_classes": unique_join(sorted(entry["priority_classes"])),
        "svtypes": unique_join(sorted(entry["svtypes"])),
        "effects": unique_join(sorted(entry["effects"])),
        "pathway_count": len(pathway_names),
        "pathways": unique_join(pathway_names),
        "variant_ids": unique_join(sorted(entry["variant_ids"])),
        "carrier_samples": unique_join(sorted(entry["carrier_samples"]))
    }
    gene_variant_rows.append(row)
    candidate_gene_pathway_rows.append(row)

gene_variant_rows.sort(
    key=lambda row: (
        -as_float(row["max_priority_score"]),
        -as_int(row["high_priority_variant_count"]),
        -as_int(row["variant_count"]),
        row["gene"]
    )
)

candidate_gene_pathway_rows.sort(
    key=lambda row: (
        -as_int(row["pathway_count"]),
        -as_float(row["max_priority_score"]),
        row["gene"]
    )
)

high_priority_gene_rows = [
    row for row in gene_variant_rows
    if as_int(row["high_priority_variant_count"]) > 0
    or as_int(row["moderate_priority_variant_count"]) > 0
]

background_genes = set()
for genes in pathway_to_genes.values():
    background_genes.update(genes)

if not background_genes:
    background_genes = set(candidate_gene_set)

tested_genes = candidate_gene_set & background_genes
if not tested_genes:
    tested_genes = set(candidate_gene_set)

high_tested_genes = high_priority_gene_set & background_genes
if not high_tested_genes:
    high_tested_genes = set(high_priority_gene_set)

pathway_rows = []

for pathway, pathway_genes in sorted(pathway_to_genes.items()):
    pathway_background = pathway_genes & background_genes
    overlap = tested_genes & pathway_genes
    high_overlap = high_tested_genes & pathway_genes

    if not overlap:
        continue

    variant_ids = set()
    high_variant_ids = set()

    for row in pathway_variant_memberships:
        if row["gene_set"] != pathway:
            continue
        variant_ids.add(row["variant_id"])
        if row["priority_class"] in {"high", "moderate"}:
            high_variant_ids.add(row["variant_id"])

    pvalue = hypergeom_sf(
        len(overlap),
        len(pathway_background),
        len(background_genes),
        len(tested_genes)
    )

    pathway_rows.append({
        "gene_set": pathway,
        "description": pathway_description.get(pathway, ""),
        "pathway_gene_count": len(pathway_background),
        "candidate_gene_count": len(tested_genes),
        "overlap_gene_count": len(overlap),
        "overlap_genes": unique_join(sorted(overlap)),
        "high_priority_overlap_gene_count": len(high_overlap),
        "high_priority_overlap_genes": unique_join(sorted(high_overlap)),
        "variant_count": len(variant_ids),
        "high_priority_variant_count": len(high_variant_ids),
        "pvalue": pvalue,
        "padj": "",
        "variant_ids": unique_join(sorted(variant_ids))
    })

benjamini_hochberg(pathway_rows, "pvalue", "padj")

pathway_rows.sort(
    key=lambda row: (
        as_float(row["padj"], 1),
        -as_int(row["high_priority_overlap_gene_count"]),
        -as_int(row["overlap_gene_count"]),
        row["gene_set"]
    )
)

disease_gene_rows = [
    row for row in gene_variant_rows
    if row["is_disease_gene"] == "yes"
]

summary_rows = [
    {"metric": "prioritized_structural_variants", "value": len(priority_rows)},
    {"metric": "candidate_genes", "value": len(gene_variant_rows)},
    {"metric": "high_or_moderate_priority_candidate_genes", "value": len(high_priority_gene_rows)},
    {"metric": "disease_candidate_genes", "value": len(disease_gene_rows)},
    {"metric": "gene_sets_available", "value": len(pathway_to_genes)},
    {"metric": "pathways_with_candidate_gene_overlap", "value": len(pathway_rows)},
    {
        "metric": "pathways_with_adjusted_p_lt_0_05",
        "value": sum(1 for row in pathway_rows if as_float(row["padj"], 1) < 0.05)
    },
    {"metric": "pathway_variant_memberships", "value": len(pathway_variant_memberships)}
]

write_tsv(
    GENE_VARIANT_SUMMARY_OUT,
    gene_variant_rows,
    [
        "gene",
        "variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "low_priority_variant_count",
        "limited_priority_variant_count",
        "max_priority_score",
        "is_disease_gene",
        "disease_category",
        "disease_area",
        "evidence_level",
        "priority_classes",
        "svtypes",
        "effects",
        "pathway_count",
        "pathways",
        "variant_ids",
        "carrier_samples"
    ]
)

write_tsv(
    HIGH_PRIORITY_GENE_SUMMARY_OUT,
    high_priority_gene_rows,
    [
        "gene",
        "variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "low_priority_variant_count",
        "limited_priority_variant_count",
        "max_priority_score",
        "is_disease_gene",
        "disease_category",
        "disease_area",
        "evidence_level",
        "priority_classes",
        "svtypes",
        "effects",
        "pathway_count",
        "pathways",
        "variant_ids",
        "carrier_samples"
    ]
)

write_tsv(
    CANDIDATE_GENE_PATHWAY_SUMMARY_OUT,
    candidate_gene_pathway_rows,
    [
        "gene",
        "variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "low_priority_variant_count",
        "limited_priority_variant_count",
        "max_priority_score",
        "is_disease_gene",
        "disease_category",
        "disease_area",
        "evidence_level",
        "priority_classes",
        "svtypes",
        "effects",
        "pathway_count",
        "pathways",
        "variant_ids",
        "carrier_samples"
    ]
)

write_tsv(
    PATHWAY_MEMBERSHIP_OUT,
    pathway_variant_memberships,
    [
        "gene_set",
        "description",
        "gene",
        "variant_id",
        "svtype",
        "primary_sv_effect",
        "priority_class",
        "priority_score",
        "carrier_samples",
        "candidate_gene_is_disease_gene"
    ]
)

write_tsv(
    PATHWAY_ENRICHMENT_OUT,
    pathway_rows,
    [
        "gene_set",
        "description",
        "pathway_gene_count",
        "candidate_gene_count",
        "overlap_gene_count",
        "overlap_genes",
        "high_priority_overlap_gene_count",
        "high_priority_overlap_genes",
        "variant_count",
        "high_priority_variant_count",
        "pvalue",
        "padj",
        "variant_ids"
    ]
)

write_tsv(
    DISEASE_GENE_SUMMARY_OUT,
    disease_gene_rows,
    [
        "gene",
        "variant_count",
        "high_priority_variant_count",
        "moderate_priority_variant_count",
        "low_priority_variant_count",
        "limited_priority_variant_count",
        "max_priority_score",
        "is_disease_gene",
        "disease_category",
        "disease_area",
        "evidence_level",
        "priority_classes",
        "svtypes",
        "effects",
        "pathway_count",
        "pathways",
        "variant_ids",
        "carrier_samples"
    ]
)

write_tsv(SUMMARY_OUT, summary_rows, ["metric", "value"])
write_csv(ISSUES_OUT, issues, ["severity", "source", "item", "issue"])

manifest = {
    "status": "PASS" if not any(row["severity"] == "ERROR" for row in issues) else "FAIL",
    "inputs": {
        "prioritized_structural_variants": str(PRIORITIZED_VARIANTS),
        "high_priority_structural_variants": str(HIGH_PRIORITY_VARIANTS),
        "priority_gene_summary": str(PRIORITY_GENE_SUMMARY),
        "gene_set_memberships": str(GENE_SET_MEMBERSHIPS),
        "gene_sets": str(GENE_SETS),
        "disease_genes": str(DISEASE_GENES)
    },
    "outputs": {
        "gene_variant_summary": str(GENE_VARIANT_SUMMARY_OUT),
        "high_priority_gene_summary": str(HIGH_PRIORITY_GENE_SUMMARY_OUT),
        "candidate_gene_pathway_summary": str(CANDIDATE_GENE_PATHWAY_SUMMARY_OUT),
        "pathway_variant_memberships": str(PATHWAY_MEMBERSHIP_OUT),
        "pathway_enrichment_summary": str(PATHWAY_ENRICHMENT_OUT),
        "disease_gene_pathway_summary": str(DISEASE_GENE_SUMMARY_OUT),
        "gene_and_pathway_summary": str(SUMMARY_OUT),
        "issues": str(ISSUES_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

top_gene_rows = []
for row in gene_variant_rows[:10]:
    top_gene_rows.append(
        "<tr>"
        f"<td>{html.escape(row['gene'])}</td>"
        f"<td>{html.escape(str(row['variant_count']))}</td>"
        f"<td>{html.escape(str(row['high_priority_variant_count']))}</td>"
        f"<td>{html.escape(str(row['max_priority_score']))}</td>"
        f"<td>{html.escape(row['is_disease_gene'])}</td>"
        f"<td>{html.escape(row['pathways'])}</td>"
        "</tr>"
    )

top_pathway_rows = []
for row in pathway_rows[:10]:
    top_pathway_rows.append(
        "<tr>"
        f"<td>{html.escape(row['gene_set'])}</td>"
        f"<td>{html.escape(str(row['overlap_gene_count']))}</td>"
        f"<td>{html.escape(str(row['high_priority_overlap_gene_count']))}</td>"
        f"<td>{html.escape(str(row['padj']))}</td>"
        f"<td>{html.escape(row['overlap_genes'])}</td>"
        "</tr>"
    )

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Gene and pathway summary</title>
</head>
<body>
  <h1>Gene and pathway summary</h1>
  <p>This node summarizes candidate genes and pathways affected by prioritized structural variants.</p>

  <h2>Key Results</h2>
  <ul>
    <li>Candidate genes: <code>{html.escape(str(summary_lookup.get("candidate_genes", 0)))}</code></li>
    <li>High/moderate-priority candidate genes: <code>{html.escape(str(summary_lookup.get("high_or_moderate_priority_candidate_genes", 0)))}</code></li>
    <li>Disease candidate genes: <code>{html.escape(str(summary_lookup.get("disease_candidate_genes", 0)))}</code></li>
    <li>Pathways with candidate-gene overlap: <code>{html.escape(str(summary_lookup.get("pathways_with_candidate_gene_overlap", 0)))}</code></li>
  </ul>

  <h2>Top Candidate Genes</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Gene</th>
        <th>Variants</th>
        <th>High-priority variants</th>
        <th>Max score</th>
        <th>Disease gene</th>
        <th>Pathways</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_gene_rows)}
    </tbody>
  </table>

  <h2>Top Pathways</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Pathway</th>
        <th>Overlap genes</th>
        <th>High-priority genes</th>
        <th>Adjusted p-value</th>
        <th>Genes</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_pathway_rows)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="gene_variant_summary.tsv">Gene variant summary</a></li>
    <li><a href="high_priority_gene_summary.tsv">High-priority gene summary</a></li>
    <li><a href="candidate_gene_pathway_summary.tsv">Candidate gene pathway summary</a></li>
    <li><a href="pathway_variant_memberships.tsv">Pathway variant memberships</a></li>
    <li><a href="pathway_enrichment_summary.tsv">Pathway enrichment summary</a></li>
    <li><a href="disease_gene_pathway_summary.tsv">Disease gene pathway summary</a></li>
    <li><a href="gene_and_pathway_summary.tsv">Summary metrics</a></li>
    <li><a href="gene_and_pathway_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("Gene and pathway summary complete.")
print(f"Status: {manifest['status']}")
print(f"Candidate genes: {len(gene_variant_rows)}")
print(f"Pathways with candidate-gene overlap: {len(pathway_rows)}")
print(f"Outputs written to: {OUTDIR}")

if manifest["status"] == "FAIL":
    raise SystemExit(f"Gene and pathway summary failed. See {ISSUES_OUT}")