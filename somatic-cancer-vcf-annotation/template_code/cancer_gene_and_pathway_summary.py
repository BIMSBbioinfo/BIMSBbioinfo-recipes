#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("cancer_gene_and_pathway_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

PRIORITIZED_PATH = Path("prioritize_somatic_cancer_variants/prioritized_somatic_variants.tsv")
TOP_VARIANTS_PATH = Path("prioritize_somatic_cancer_variants/top_somatic_candidate_variants.tsv")
CANCER_GENES_PATH = Path("check_somatic_annotation_resources/cancer_genes.tsv")
GENE_SET_MEMBERSHIP_PATH = Path("check_somatic_annotation_resources/gene_set_memberships.tsv")
GENE_SETS_TABLE_PATH = Path("check_somatic_annotation_resources/gene_sets.tsv")
INPUT_JSON = Path("input.json")

GENE_SUMMARY_PATH = OUTDIR / "cancer_gene_variant_summary.tsv"
CANDIDATE_GENES_PATH = OUTDIR / "candidate_cancer_genes.tsv"
RECURRENT_GENES_PATH = OUTDIR / "recurrently_affected_genes.tsv"
ACTIONABLE_GENES_PATH = OUTDIR / "actionable_cancer_genes.tsv"
PATHWAY_ENRICHMENT_PATH = OUTDIR / "pathway_enrichment.tsv"
PATHWAY_GENE_LINKS_PATH = OUTDIR / "pathway_candidate_gene_links.tsv"
SUMMARY_PATH = OUTDIR / "cancer_gene_pathway_summary.tsv"
ISSUES_PATH = OUTDIR / "cancer_gene_pathway_issues.csv"
MANIFEST_PATH = OUTDIR / "cancer_gene_pathway_manifest.json"
REPORT_PATH = OUTDIR / "report.html"

GENE_ALIASES = ["gene", "gene_name", "symbol", "gene_symbol", "gene_id"]
SAMPLE_ALIASES = ["tumor_sample", "sample", "sample_id", "tumor"]
PATIENT_ALIASES = ["patient_id", "case_id", "patient", "case"]
TUMOR_TYPE_ALIASES = ["tumor_type", "cancer_type", "diagnosis"]
ROLE_ALIASES = ["cancer_gene_role", "role", "oncogene_tsg", "gene_role"]
EVIDENCE_ALIASES = ["evidence", "evidence_level", "source", "curation_source"]
TIER_ALIASES = ["priority_tier", "tier"]
SCORE_ALIASES = ["priority_score", "score"]
ACTIONABLE_ALIASES = ["actionable", "actionability", "actionability_level"]
DRIVER_ALIASES = ["known_driver_candidate", "driver_candidate", "known_cancer_variant"]
IMPACT_ALIASES = ["impact", "consequence_severity", "variant_impact"]
CONSEQUENCE_ALIASES = ["consequence", "variant_consequence", "effect"]
VARIANT_ID_ALIASES = ["variant_id", "variant_key", "normalized_variant_id"]
GENE_SET_ALIASES = ["gene_set", "set_name", "pathway", "pathway_name", "term", "name"]
GENE_MEMBER_ALIASES = ["gene", "gene_name", "gene_symbol", "symbol", "member", "member_gene"]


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


def to_int(value, default=0):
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
        "known",
        "matched",
        "actionable",
        "tier_1_actionable_or_known_driver",
    }


def tier_rank(tier):
    order = {
        "tier_1_actionable_or_known_driver": 1,
        "tier_2_likely_relevant": 2,
        "tier_3_candidate": 3,
        "tier_4_low_priority_or_review": 4,
    }
    return order.get(str(tier), 9)


def input_value(key, default=""):
    if not INPUT_JSON.exists():
        return default

    try:
        data = json.loads(INPUT_JSON.read_text(encoding="utf-8-sig"))
    except Exception:
        return default

    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default

    return value


def split_gene_list(value):
    if not value:
        return []

    cleaned = str(value).replace(",", ";").replace("|", ";")
    return [gene.strip() for gene in cleaned.split(";") if gene.strip()]


def load_cancer_gene_table():
    rows = read_tsv(CANCER_GENES_PATH)
    genes = {}

    for row in rows:
        gene = pick(row, GENE_ALIASES).upper()
        if not gene:
            continue

        genes[gene] = {
            "cancer_gene_role": pick(row, ROLE_ALIASES),
            "cancer_gene_evidence": pick(row, EVIDENCE_ALIASES),
        }

    return genes


def load_gene_sets_from_memberships():
    gene_sets = defaultdict(set)

    for row in read_tsv(GENE_SET_MEMBERSHIP_PATH):
        set_name = pick(row, GENE_SET_ALIASES)
        gene = pick(row, GENE_MEMBER_ALIASES)

        if not set_name or not gene:
            values = list(row.values())
            if len(values) >= 2:
                set_name = set_name or values[0]
                gene = gene or values[-1]

        if set_name and gene:
            gene_sets[set_name].add(gene.upper())

    return gene_sets


def load_gene_sets_from_table():
    gene_sets = defaultdict(set)

    for row in read_tsv(GENE_SETS_TABLE_PATH):
        set_name = pick(row, GENE_SET_ALIASES)
        genes = pick(row, ["genes", "members", "gene_members", "gene_symbols"])

        if set_name and genes:
            for gene in split_gene_list(genes):
                gene_sets[set_name].add(gene.upper())

    return gene_sets


def load_gene_sets_from_gmt():
    gene_sets = defaultdict(set)
    gmt_path = Path(input_value("GENE_SETS", "input/reference/cancer_gene_sets.gmt"))

    if not gmt_path.exists():
        return gene_sets

    with gmt_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for raw in fh:
            parts = raw.rstrip("\n\r").split("\t")
            if len(parts) < 3:
                continue

            set_name = parts[0].strip()
            for gene in parts[2:]:
                gene = gene.strip()
                if gene:
                    gene_sets[set_name].add(gene.upper())

    return gene_sets


def load_gene_sets():
    gene_sets = load_gene_sets_from_memberships()

    if not gene_sets:
        gene_sets = load_gene_sets_from_table()

    if not gene_sets:
        gene_sets = load_gene_sets_from_gmt()

    return dict(gene_sets)


def hypergeom_sf(k, K, n, N):
    if N <= 0 or K <= 0 or n <= 0 or k <= 0:
        return 1.0

    max_i = min(K, n)
    denom = math.comb(N, n)
    if denom == 0:
        return 1.0

    p = 0.0
    for i in range(k, max_i + 1):
        if n - i > N - K:
            continue
        p += math.comb(K, i) * math.comb(N - K, n - i) / denom

    return min(max(p, 0.0), 1.0)


def bh_adjust(pvalues):
    n = len(pvalues)
    indexed = sorted(enumerate(pvalues), key=lambda item: item[1])
    adjusted = [1.0] * n
    previous = 1.0

    for rank, (idx, pvalue) in reversed(list(enumerate(indexed, start=1))):
        value = min(previous, pvalue * n / rank)
        adjusted[idx] = min(value, 1.0)
        previous = value

    return adjusted


issues = []

prioritized_rows = read_tsv(PRIORITIZED_PATH)
top_rows = read_tsv(TOP_VARIANTS_PATH)

if not prioritized_rows:
    issues.append({
        "level": "ERROR",
        "source": "Prioritize Somatic Cancer Variants",
        "item": str(PRIORITIZED_PATH),
        "message": "Prioritized somatic variant table is missing or empty",
    })
    write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])
    raise SystemExit("Cancer gene and pathway summary failed. See " + str(ISSUES_PATH))

cancer_gene_table = load_cancer_gene_table()
gene_sets = load_gene_sets()

if not cancer_gene_table:
    issues.append({
        "level": "WARNING",
        "source": "Check Somatic Annotation Resources",
        "item": str(CANCER_GENES_PATH),
        "message": "Cancer gene table is missing or empty; gene roles will be inferred only from prioritized variants",
    })

if not gene_sets:
    issues.append({
        "level": "WARNING",
        "source": "Check Somatic Annotation Resources",
        "item": str(GENE_SET_MEMBERSHIP_PATH),
        "message": "No gene sets found; pathway enrichment will be empty",
    })

by_gene = defaultdict(list)

for row in prioritized_rows:
    gene = pick(row, GENE_ALIASES).upper()
    if not gene or gene == "NA":
        continue
    by_gene[gene].append(row)

gene_summary_rows = []

for gene, rows in by_gene.items():
    samples = sorted({pick(row, SAMPLE_ALIASES) for row in rows if pick(row, SAMPLE_ALIASES)})
    patients = sorted({pick(row, PATIENT_ALIASES) for row in rows if pick(row, PATIENT_ALIASES)})
    tumor_types = sorted({pick(row, TUMOR_TYPE_ALIASES) for row in rows if pick(row, TUMOR_TYPE_ALIASES)})

    tiers = [pick(row, TIER_ALIASES) for row in rows]
    scores = [to_int(pick(row, SCORE_ALIASES), 0) for row in rows]
    best_tier = sorted(tiers, key=tier_rank)[0] if tiers else ""
    best_score = max(scores) if scores else 0

    actionable_count = sum(is_truthy(pick(row, ACTIONABLE_ALIASES)) for row in rows)
    driver_count = sum(is_truthy(pick(row, DRIVER_ALIASES)) for row in rows)
    high_impact_count = sum(pick(row, IMPACT_ALIASES).lower() == "high" for row in rows)
    moderate_impact_count = sum(pick(row, IMPACT_ALIASES).lower() == "moderate" for row in rows)

    variant_ids = sorted({pick(row, VARIANT_ID_ALIASES) for row in rows if pick(row, VARIANT_ID_ALIASES)})
    consequences = sorted({pick(row, CONSEQUENCE_ALIASES) for row in rows if pick(row, CONSEQUENCE_ALIASES)})

    cancer_info = cancer_gene_table.get(gene, {})

    gene_summary_rows.append({
        "gene": gene,
        "variant_count": len(rows),
        "tumor_sample_count": len(samples),
        "patient_count": len(patients),
        "tumor_samples": ";".join(samples),
        "patients": ";".join(patients),
        "tumor_types": ";".join(tumor_types),
        "best_priority_tier": best_tier,
        "best_priority_score": best_score,
        "tier_1_variants": sum(tier == "tier_1_actionable_or_known_driver" for tier in tiers),
        "tier_2_variants": sum(tier == "tier_2_likely_relevant" for tier in tiers),
        "tier_3_variants": sum(tier == "tier_3_candidate" for tier in tiers),
        "actionable_variants": actionable_count,
        "known_driver_candidate_variants": driver_count,
        "high_impact_variants": high_impact_count,
        "moderate_impact_variants": moderate_impact_count,
        "cancer_gene_role": cancer_info.get("cancer_gene_role", pick(rows[0], ROLE_ALIASES)),
        "cancer_gene_evidence": cancer_info.get("cancer_gene_evidence", ""),
        "variant_ids": ";".join(variant_ids),
        "consequences": ";".join(consequences),
    })

gene_summary_rows.sort(
    key=lambda row: (
        tier_rank(row["best_priority_tier"]),
        -to_int(row["best_priority_score"]),
        -to_int(row["patient_count"]),
        row["gene"],
    )
)

gene_fields = [
    "gene",
    "variant_count",
    "tumor_sample_count",
    "patient_count",
    "tumor_samples",
    "patients",
    "tumor_types",
    "best_priority_tier",
    "best_priority_score",
    "tier_1_variants",
    "tier_2_variants",
    "tier_3_variants",
    "actionable_variants",
    "known_driver_candidate_variants",
    "high_impact_variants",
    "moderate_impact_variants",
    "cancer_gene_role",
    "cancer_gene_evidence",
    "variant_ids",
    "consequences",
]

write_tsv(GENE_SUMMARY_PATH, gene_summary_rows, gene_fields)

candidate_genes = [
    row for row in gene_summary_rows
    if row["best_priority_tier"] in {
        "tier_1_actionable_or_known_driver",
        "tier_2_likely_relevant",
        "tier_3_candidate",
    }
    or to_int(row["actionable_variants"]) > 0
    or to_int(row["known_driver_candidate_variants"]) > 0
]

write_tsv(CANDIDATE_GENES_PATH, candidate_genes, gene_fields)

recurrent_genes = [
    row for row in gene_summary_rows
    if to_int(row["patient_count"]) >= 2 or to_int(row["tumor_sample_count"]) >= 2
]

write_tsv(RECURRENT_GENES_PATH, recurrent_genes, gene_fields)

actionable_genes = [
    row for row in gene_summary_rows
    if to_int(row["actionable_variants"]) > 0
    or row["best_priority_tier"] == "tier_1_actionable_or_known_driver"
]

write_tsv(ACTIONABLE_GENES_PATH, actionable_genes, gene_fields)

query_genes = {row["gene"] for row in candidate_genes}
if not query_genes:
    query_genes = {row["gene"] for row in gene_summary_rows[:25]}

observed_genes = set(by_gene)
gene_set_background = set()
for members in gene_sets.values():
    gene_set_background.update(members)

background = gene_set_background | observed_genes
query_genes = query_genes & background

pathway_rows = []
pathway_links = []

N = len(background)
n = len(query_genes)

for set_name, members in gene_sets.items():
    members = set(members) & background
    overlap = sorted(members & query_genes)

    if not members:
        continue

    K = len(members)
    k = len(overlap)
    pvalue = hypergeom_sf(k, K, n, N)

    pathway_rows.append({
        "gene_set": set_name,
        "background_genes": N,
        "query_genes": n,
        "set_size": K,
        "overlap_count": k,
        "overlap_genes": ";".join(overlap),
        "pvalue": pvalue,
        "padj": "",
    })

    for gene in overlap:
        pathway_links.append({
            "gene_set": set_name,
            "gene": gene,
        })

padj = bh_adjust([row["pvalue"] for row in pathway_rows])
for row, adj in zip(pathway_rows, padj):
    row["pvalue"] = f"{row['pvalue']:.6g}"
    row["padj"] = f"{adj:.6g}"

pathway_rows.sort(
    key=lambda row: (
        float(row["padj"]) if row["padj"] else 1.0,
        -to_int(row["overlap_count"]),
        row["gene_set"],
    )
)

write_tsv(
    PATHWAY_ENRICHMENT_PATH,
    pathway_rows,
    [
        "gene_set",
        "background_genes",
        "query_genes",
        "set_size",
        "overlap_count",
        "overlap_genes",
        "pvalue",
        "padj",
    ],
)

write_tsv(PATHWAY_GENE_LINKS_PATH, pathway_links, ["gene_set", "gene"])

status = "PASS"
if any(row["level"] == "WARNING" for row in issues):
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "prioritized_variant_rows", "value": len(prioritized_rows)},
    {"metric": "genes_with_prioritized_variants", "value": len(gene_summary_rows)},
    {"metric": "candidate_cancer_genes", "value": len(candidate_genes)},
    {"metric": "recurrently_affected_genes", "value": len(recurrent_genes)},
    {"metric": "actionable_cancer_genes", "value": len(actionable_genes)},
    {"metric": "gene_sets_available", "value": len(gene_sets)},
    {"metric": "pathways_tested", "value": len(pathway_rows)},
    {"metric": "significant_pathways_fdr_0_05", "value": sum(float(row["padj"]) < 0.05 for row in pathway_rows if row["padj"])},
]

write_tsv(SUMMARY_PATH, summary_rows, ["metric", "value"])
write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])

manifest = {
    "status": status,
    "inputs": {
        "prioritized_somatic_variants": str(PRIORITIZED_PATH),
        "top_somatic_candidate_variants": str(TOP_VARIANTS_PATH),
        "cancer_genes": str(CANCER_GENES_PATH),
        "gene_set_memberships": str(GENE_SET_MEMBERSHIP_PATH),
    },
    "outputs": {
        "cancer_gene_variant_summary": str(GENE_SUMMARY_PATH),
        "candidate_cancer_genes": str(CANDIDATE_GENES_PATH),
        "recurrently_affected_genes": str(RECURRENT_GENES_PATH),
        "actionable_cancer_genes": str(ACTIONABLE_GENES_PATH),
        "pathway_enrichment": str(PATHWAY_ENRICHMENT_PATH),
        "pathway_candidate_gene_links": str(PATHWAY_GENE_LINKS_PATH),
        "summary": str(SUMMARY_PATH),
        "issues": str(ISSUES_PATH),
        "report": str(REPORT_PATH),
    },
}

MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

gene_html = []
for row in candidate_genes[:20]:
    gene_html.append(
        "<tr>"
        f"<td>{html.escape(row['gene'])}</td>"
        f"<td>{html.escape(row['best_priority_tier'])}</td>"
        f"<td>{html.escape(str(row['best_priority_score']))}</td>"
        f"<td>{html.escape(str(row['patient_count']))}</td>"
        f"<td>{html.escape(str(row['variant_count']))}</td>"
        f"<td>{html.escape(str(row['actionable_variants']))}</td>"
        f"<td>{html.escape(row['cancer_gene_role'])}</td>"
        "</tr>"
    )

pathway_html = []
for row in pathway_rows[:20]:
    pathway_html.append(
        "<tr>"
        f"<td>{html.escape(row['gene_set'])}</td>"
        f"<td>{html.escape(str(row['overlap_count']))}</td>"
        f"<td>{html.escape(row['padj'])}</td>"
        f"<td>{html.escape(row['overlap_genes'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Cancer gene and pathway summary</title>
</head>
<body>
  <h1>Cancer gene and pathway summary</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Genes with prioritized variants: <code>{len(gene_summary_rows)}</code></li>
    <li>Candidate cancer genes: <code>{len(candidate_genes)}</code></li>
    <li>Recurrently affected genes: <code>{len(recurrent_genes)}</code></li>
    <li>Actionable genes: <code>{len(actionable_genes)}</code></li>
    <li>Pathways tested: <code>{len(pathway_rows)}</code></li>
  </ul>

  <h2>Top candidate genes</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Gene</th>
        <th>Best tier</th>
        <th>Best score</th>
        <th>Patients</th>
        <th>Variants</th>
        <th>Actionable variants</th>
        <th>Cancer role</th>
      </tr>
    </thead>
    <tbody>
      {''.join(gene_html)}
    </tbody>
  </table>

  <h2>Top pathway results</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Gene set</th>
        <th>Overlap</th>
        <th>Adjusted p-value</th>
        <th>Candidate genes</th>
      </tr>
    </thead>
    <tbody>
      {''.join(pathway_html)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="cancer_gene_variant_summary.tsv">cancer_gene_variant_summary.tsv</a></li>
    <li><a href="candidate_cancer_genes.tsv">candidate_cancer_genes.tsv</a></li>
    <li><a href="recurrently_affected_genes.tsv">recurrently_affected_genes.tsv</a></li>
    <li><a href="actionable_cancer_genes.tsv">actionable_cancer_genes.tsv</a></li>
    <li><a href="pathway_enrichment.tsv">pathway_enrichment.tsv</a></li>
    <li><a href="pathway_candidate_gene_links.tsv">pathway_candidate_gene_links.tsv</a></li>
    <li><a href="cancer_gene_pathway_summary.tsv">cancer_gene_pathway_summary.tsv</a></li>
    <li><a href="cancer_gene_pathway_issues.csv">cancer_gene_pathway_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT_PATH.write_text(report_html, encoding="utf-8")

print("Cancer gene and pathway summary complete.")
print(f"Status: {status}")
print(f"Candidate genes: {len(candidate_genes)}")
print(f"Pathways tested: {len(pathway_rows)}")
print(f"Outputs written to: {OUTDIR}")