#!/usr/bin/env python3

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("target_enrichment")
OUTDIR.mkdir(parents=True, exist_ok=True)

DE_DIR = Path("differential_mirna_expression_report")

DE_SUMMARIES = [
    DE_DIR / "differential_mirna_summary.tsv",
    DE_DIR / "differential_expression_summary.tsv",
]

TARGET_TABLE_DEFAULTS = [
    Path("input/reference/mirna_targets.tsv"),
    Path("prepare_target_reference/mirna_targets.tsv"),
]

GMT_DEFAULTS = [
    Path("input/reference/target_featuresets.gmt"),
    Path("input/reference/target_gene_sets.gmt"),
]

MRNA_DEFAULTS = [
    Path("input/matched_mrna_differential_expression.tsv"),
    Path("matched_mrna_differential_expression.tsv"),
]

TARGETS_OUT = OUTDIR / "differential_mirna_targets.tsv"
GENE_SUMMARY_OUT = OUTDIR / "target_gene_summary.tsv"
ENRICHMENT_OUT = OUTDIR / "target_featureset_enrichment.tsv"
INVERSE_OUT = OUTDIR / "mirna_mrna_inverse_pairs.tsv"
SUMMARY_OUT = OUTDIR / "target_enrichment_summary.tsv"
ISSUES_OUT = OUTDIR / "target_enrichment_issues.csv"
REPORT_OUT = OUTDIR / "report.html"
MANIFEST_OUT = OUTDIR / "target_enrichment_manifest.json"


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def load_inputs():
    input_json = Path("input.json")

    if not input_json.exists():
        return {}

    with input_json.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def first_existing(paths):
    for path in paths:
        if path.exists():
            return path

    return None


def find_col(fieldnames, candidates):
    if not fieldnames:
        return None

    lookup = {name.lower(): name for name in fieldnames}

    for candidate in candidates:
        hit = lookup.get(candidate.lower())
        if hit:
            return hit

    return None


def parse_float(value):
    if value is None:
        return None

    value = str(value).strip()

    if value == "" or value.upper() == "NA":
        return None

    try:
        out = float(value)
    except ValueError:
        return None

    if math.isnan(out):
        return None

    return out


def list_de_tables():
    tables = []

    for summary in DE_SUMMARIES:
        if not summary.exists():
            continue

        with summary.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")

            contrast_col = find_col(
                reader.fieldnames,
                ["contrast", "contrast_name", "comparison"]
            )

            result_col = find_col(
                reader.fieldnames,
                [
                    "result_table",
                    "results",
                    "deseq2_results",
                    "path",
                ]
            )

            if result_col is None:
                continue

            for row in reader:
                result_path = (row.get(result_col) or "").strip()

                if not result_path:
                    continue

                path = Path(result_path)

                if not path.exists():
                    path = Path(result_path.replace("\\", "/"))

                if not path.exists():
                    continue

                contrast = path.parent.name

                if contrast_col is not None:
                    value = (row.get(contrast_col) or "").strip()
                    if value:
                        contrast = value

                tables.append({
                    "contrast": contrast,
                    "path": path,
                    "source": str(summary),
                })

    if tables:
        return tables

    if DE_DIR.exists():
        for path in sorted(DE_DIR.glob("*/deseq2_results.tsv")):
            tables.append({
                "contrast": path.parent.name,
                "path": path,
                "source": "directory_scan",
            })

    return tables


def classify_mirna(log2fc, padj, padj_threshold, log2fc_threshold):
    if padj is None:
        return "not_tested"

    if padj > padj_threshold:
        return "not_significant"

    if log2fc is None:
        return "significant_no_log2fc"

    if log2fc >= log2fc_threshold:
        return "upregulated"

    if log2fc <= -log2fc_threshold:
        return "downregulated"

    return "significant_low_fc"


def read_de_rows(table, padj_threshold, log2fc_threshold):
    rows = []

    with table["path"].open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        mirna_col = find_col(
            reader.fieldnames,
            [
                "feature_id",
                "mirna",
                "mirna_id",
                "miRNA",
                "gene",
                "gene_id",
                "id",
            ]
        )

        log2fc_col = find_col(
            reader.fieldnames,
            [
                "log2FoldChange",
                "log2_fold_change",
                "log2fc",
                "logFC",
            ]
        )

        pvalue_col = find_col(
            reader.fieldnames,
            ["pvalue", "p_value", "pval"]
        )

        padj_col = find_col(
            reader.fieldnames,
            ["padj", "fdr", "qvalue", "q_value", "adj_pvalue"]
        )

        if mirna_col is None:
            raise SystemExit(f"No miRNA column found in {table['path']}")

        if log2fc_col is None:
            raise SystemExit(
                f"No log2 fold-change column found in {table['path']}"
            )

        if padj_col is None:
            raise SystemExit(
                f"No adjusted p-value column found in {table['path']}"
            )

        for row in reader:
            mirna = (row.get(mirna_col) or "").strip()

            if not mirna:
                continue

            log2fc = parse_float(row.get(log2fc_col))
            pvalue = parse_float(row.get(pvalue_col)) if pvalue_col else None
            padj = parse_float(row.get(padj_col))

            regulation = classify_mirna(
                log2fc=log2fc,
                padj=padj,
                padj_threshold=padj_threshold,
                log2fc_threshold=log2fc_threshold,
            )

            rows.append({
                "contrast": table["contrast"],
                "mirna": mirna,
                "log2FoldChange": log2fc,
                "pvalue": pvalue,
                "padj": padj,
                "regulation": regulation,
            })

    return rows


def read_target_table(path):
    targets = defaultdict(list)
    issues = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit(f"Target table has no header: {path}")

        mirna_col = find_col(
            reader.fieldnames,
            ["mirna", "miRNA", "mirna_id", "feature_id"]
        )

        target_col = find_col(
            reader.fieldnames,
            [
                "target_gene",
                "target",
                "gene",
                "gene_id",
                "target_id",
            ]
        )

        evidence_col = find_col(
            reader.fieldnames,
            ["evidence", "source", "method"]
        )

        if mirna_col is None or target_col is None:
            raise SystemExit(
                "Target table must contain miRNA and target gene columns."
            )

        for row_number, row in enumerate(reader, start=2):
            mirna = (row.get(mirna_col) or "").strip()
            target = (row.get(target_col) or "").strip()

            if not mirna or not target:
                issues.append({
                    "severity": "WARNING",
                    "source": str(path),
                    "row": row_number,
                    "issue": "Target table row has empty miRNA or target gene",
                })
                continue

            evidence = ""

            if evidence_col is not None:
                evidence = (row.get(evidence_col) or "").strip()

            targets[mirna].append({
                "target_gene": target,
                "evidence": evidence,
            })

    if not targets:
        raise SystemExit(f"No usable miRNA-target rows found in {path}")

    return targets, issues


def read_gmt(path):
    gene_sets = {}

    if path is None or not path.exists():
        return gene_sets

    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")

            if not line:
                continue

            parts = line.split("\t")

            if len(parts) < 3:
                continue

            name = parts[0]
            description = parts[1]
            genes = sorted(set(gene for gene in parts[2:] if gene))

            gene_sets[name] = {
                "description": description,
                "genes": genes,
            }

    return gene_sets


def read_mrna_results(path):
    if path is None or not path.exists():
        return {}

    out = {}

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        gene_col = find_col(
            reader.fieldnames,
            ["gene_id", "gene", "target_gene", "feature_id"]
        )

        log2fc_col = find_col(
            reader.fieldnames,
            [
                "log2FoldChange",
                "log2_fold_change",
                "log2fc",
                "logFC",
            ]
        )

        pvalue_col = find_col(
            reader.fieldnames,
            ["pvalue", "p_value", "pval"]
        )

        padj_col = find_col(
            reader.fieldnames,
            ["padj", "fdr", "qvalue", "q_value", "adj_pvalue"]
        )

        if gene_col is None or log2fc_col is None:
            return out

        for row in reader:
            gene = (row.get(gene_col) or "").strip()

            if not gene:
                continue

            out[gene] = {
                "mrna_log2FoldChange": parse_float(row.get(log2fc_col)),
                "mrna_pvalue": (
                    parse_float(row.get(pvalue_col))
                    if pvalue_col else None
                ),
                "mrna_padj": (
                    parse_float(row.get(padj_col))
                    if padj_col else None
                ),
            }

    return out


def hypergeom_sf(k, K, n, N):
    if N <= 0 or n <= 0 or K <= 0 or k <= 0:
        return 1.0

    denominator = math.comb(N, n)

    if denominator == 0:
        return 1.0

    total = 0
    max_i = min(K, n)

    for i in range(k, max_i + 1):
        if n - i > N - K:
            continue

        total += math.comb(K, i) * math.comb(N - K, n - i)

    return min(1.0, total / denominator)


def bh_adjust(pvalues):
    indexed = [
        (idx, pvalue)
        for idx, pvalue in enumerate(pvalues)
        if pvalue is not None
    ]

    adjusted = [None for _ in pvalues]

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    running = 1.0

    for rank_from_end, (idx, pvalue) in enumerate(
        reversed(indexed),
        start=1,
    ):
        rank = m - rank_from_end + 1
        value = min(running, pvalue * m / rank)
        running = value
        adjusted[idx] = value

    return adjusted


def annotate_targets(de_rows, target_map):
    out = []
    missing_target_mirnas = set()

    for row in de_rows:
        mirna = row["mirna"]
        targets = target_map.get(mirna, [])

        if not targets:
            missing_target_mirnas.add(mirna)
            continue

        for target in targets:
            out.append({
                "contrast": row["contrast"],
                "mirna": mirna,
                "mirna_log2FoldChange": (
                    "" if row["log2FoldChange"] is None
                    else row["log2FoldChange"]
                ),
                "mirna_pvalue": (
                    "" if row["pvalue"] is None
                    else row["pvalue"]
                ),
                "mirna_padj": (
                    "" if row["padj"] is None
                    else row["padj"]
                ),
                "mirna_regulation": row["regulation"],
                "target_gene": target["target_gene"],
                "target_evidence": target["evidence"],
            })

    return out, missing_target_mirnas


def summarize_target_genes(target_rows):
    grouped = defaultdict(list)

    for row in target_rows:
        if row["mirna_regulation"] not in [
            "upregulated",
            "downregulated",
            "significant_low_fc",
        ]:
            continue

        key = (
            row["contrast"],
            row["mirna_regulation"],
            row["target_gene"],
        )

        grouped[key].append(row["mirna"])

    out = []

    for key, mirnas in sorted(grouped.items()):
        contrast, regulation, target_gene = key
        unique_mirnas = sorted(set(mirnas))

        out.append({
            "contrast": contrast,
            "mirna_regulation": regulation,
            "target_gene": target_gene,
            "targeting_mirna_count": len(unique_mirnas),
            "targeting_mirnas": ",".join(unique_mirnas),
        })

    out.sort(
        key=lambda row: (
            row["contrast"],
            row["mirna_regulation"],
            -row["targeting_mirna_count"],
            row["target_gene"],
        )
    )

    return out


def enrichment(target_rows, gene_sets):
    if not gene_sets:
        return []

    by_contrast = defaultdict(list)

    for row in target_rows:
        by_contrast[row["contrast"]].append(row)

    out = []

    groups = [
        "upregulated",
        "downregulated",
        "significant_low_fc",
    ]

    for contrast, rows in sorted(by_contrast.items()):
        background_genes = sorted(
            set(row["target_gene"] for row in rows)
        )

        N = len(background_genes)

        if N == 0:
            continue

        background_set = set(background_genes)

        pending = []
        pvalues = []

        for regulation in groups:
            group_genes = sorted(
                set(
                    row["target_gene"]
                    for row in rows
                    if row["mirna_regulation"] == regulation
                )
            )

            n = len(group_genes)

            if n == 0:
                continue

            group_set = set(group_genes)

            for set_name, info in sorted(gene_sets.items()):
                set_genes = set(info["genes"]) & background_set
                overlap = sorted(group_set & set_genes)

                k = len(overlap)
                K = len(set_genes)

                if k == 0:
                    continue

                pvalue = hypergeom_sf(k=k, K=K, n=n, N=N)

                pending.append({
                    "contrast": contrast,
                    "mirna_regulation": regulation,
                    "gene_set": set_name,
                    "description": info["description"],
                    "overlap_count": k,
                    "group_target_count": n,
                    "set_background_count": K,
                    "background_target_count": N,
                    "pvalue": pvalue,
                    "overlap_genes": ",".join(overlap),
                })

                pvalues.append(pvalue)

        adjusted = bh_adjust(pvalues)

        for row, padj in zip(pending, adjusted):
            row["pvalue"] = f"{row['pvalue']:.6g}"
            row["padj"] = "" if padj is None else f"{padj:.6g}"
            out.append(row)

    out.sort(
        key=lambda row: (
            row["contrast"],
            row["mirna_regulation"],
            float(row["padj"]) if row["padj"] != "" else 1.0,
            row["gene_set"],
        )
    )

    return out


def inverse_pairs(target_rows, mrna_results):
    if not mrna_results:
        return []

    out = []

    for row in target_rows:
        gene = row["target_gene"]
        mrna = mrna_results.get(gene)

        if mrna is None:
            continue

        mirna_lfc = row["mirna_log2FoldChange"]
        mrna_lfc = mrna["mrna_log2FoldChange"]

        if mirna_lfc == "" or mrna_lfc is None:
            relation = "not_classified"
        elif float(row["mirna_log2FoldChange"]) > 0 and mrna_lfc < 0:
            relation = "inverse"
        elif float(row["mirna_log2FoldChange"]) < 0 and mrna_lfc > 0:
            relation = "inverse"
        else:
            relation = "same_direction"

        out.append({
            "contrast": row["contrast"],
            "mirna": row["mirna"],
            "target_gene": gene,
            "mirna_regulation": row["mirna_regulation"],
            "mirna_log2FoldChange": row["mirna_log2FoldChange"],
            "mirna_padj": row["mirna_padj"],
            "mrna_log2FoldChange": (
                "" if mrna["mrna_log2FoldChange"] is None
                else mrna["mrna_log2FoldChange"]
            ),
            "mrna_pvalue": (
                "" if mrna["mrna_pvalue"] is None
                else mrna["mrna_pvalue"]
            ),
            "mrna_padj": (
                "" if mrna["mrna_padj"] is None
                else mrna["mrna_padj"]
            ),
            "direction_relation": relation,
        })

    out.sort(
        key=lambda row: (
            row["contrast"],
            row["direction_relation"] != "inverse",
            row["target_gene"],
            row["mirna"],
        )
    )

    return out


def summary_rows(de_rows, target_rows, enrichment_rows, inverse_rows):
    out = []
    contrasts = sorted(set(row["contrast"] for row in de_rows))

    for contrast in contrasts:
        de_subset = [row for row in de_rows if row["contrast"] == contrast]
        target_subset = [
            row for row in target_rows
            if row["contrast"] == contrast
        ]
        enrich_subset = [
            row for row in enrichment_rows
            if row["contrast"] == contrast
        ]
        inverse_subset = [
            row for row in inverse_rows
            if row["contrast"] == contrast
            and row["direction_relation"] == "inverse"
        ]

        regulated = [
            row for row in de_subset
            if row["regulation"] in [
                "upregulated",
                "downregulated",
                "significant_low_fc",
            ]
        ]

        out.append({
            "contrast": contrast,
            "tested_mirnas": len(de_subset),
            "regulated_mirnas": len(regulated),
            "target_rows": len(target_subset),
            "unique_target_genes": len(
                set(row["target_gene"] for row in target_subset)
            ),
            "enriched_gene_sets": len(enrich_subset),
            "inverse_mirna_mrna_pairs": len(inverse_subset),
        })

    return out


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def make_report(summary, enrichment_rows, inverse_rows, issues):
    summary_tr = []

    for row in summary:
        summary_tr.append(
            "<tr>"
            f"<td>{html.escape(str(row['contrast']))}</td>"
            f"<td>{html.escape(str(row['regulated_mirnas']))}</td>"
            f"<td>{html.escape(str(row['unique_target_genes']))}</td>"
            f"<td>{html.escape(str(row['enriched_gene_sets']))}</td>"
            f"<td>{html.escape(str(row['inverse_mirna_mrna_pairs']))}</td>"
            "</tr>"
        )

    enrichment_tr = []

    for row in enrichment_rows[:20]:
        enrichment_tr.append(
            "<tr>"
            f"<td>{html.escape(str(row['contrast']))}</td>"
            f"<td>{html.escape(str(row['mirna_regulation']))}</td>"
            f"<td>{html.escape(str(row['gene_set']))}</td>"
            f"<td>{html.escape(str(row['overlap_count']))}</td>"
            f"<td>{html.escape(str(row['padj']))}</td>"
            "</tr>"
        )

    inverse_count = sum(
        1 for row in inverse_rows
        if row["direction_relation"] == "inverse"
    )

    issue_items = []

    for issue in issues:
        issue_items.append(
            "<li>"
            f"{html.escape(str(issue['severity']))}: "
            f"{html.escape(str(issue['issue']))}"
            "</li>"
        )

    if not issue_items:
        issue_items.append("<li>No issues detected.</li>")

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>miRNA target enrichment</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.4;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin-bottom: 1.5rem;
    }}
    th, td {{
      border: 1px solid #cccccc;
      padding: 0.4rem;
      text-align: left;
    }}
    th {{
      background: #f2f2f2;
    }}
  </style>
</head>
<body>
  <h1>miRNA target enrichment</h1>

  <h2>Summary</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Regulated miRNAs</th>
        <th>Unique target genes</th>
        <th>Enriched gene sets</th>
        <th>Inverse miRNA-mRNA pairs</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_tr)}
    </tbody>
  </table>

  <h2>Top Target Gene-Set Enrichment Rows</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>miRNA group</th>
        <th>Gene set</th>
        <th>Overlap</th>
        <th>Adjusted p-value</th>
      </tr>
    </thead>
    <tbody>
      {''.join(enrichment_tr)}
    </tbody>
  </table>

  <p>Inverse miRNA-mRNA pairs detected: {inverse_count}</p>

  <h2>Issues</h2>
  <ul>
    {''.join(issue_items)}
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="differential_mirna_targets.tsv">Differential miRNA targets</a></li>
    <li><a href="target_gene_summary.tsv">Target gene summary</a></li>
    <li><a href="target_featureset_enrichment.tsv">Target feature-set enrichment</a></li>
    <li><a href="mirna_mrna_inverse_pairs.tsv">miRNA-mRNA inverse pairs</a></li>
    <li><a href="target_enrichment_summary.tsv">Summary</a></li>
    <li><a href="target_enrichment_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

    REPORT_OUT.write_text(html_text, encoding="utf-8")


def main():
    inputs = load_inputs()

    padj_threshold = float(
        get_input_value(inputs, "PADJ_THRESHOLD", 0.05)
    )

    log2fc_threshold = float(
        get_input_value(inputs, "LOG2FC_THRESHOLD", 1.0)
    )

    target_table = Path(
        get_input_value(
            inputs,
            "TARGET_TABLE",
            str(TARGET_TABLE_DEFAULTS[0])
        )
    )

    if not target_table.exists():
        fallback = first_existing(TARGET_TABLE_DEFAULTS)
        if fallback is not None:
            target_table = fallback

    if not target_table.exists():
        raise SystemExit(f"Target table not found: {target_table}")

    gmt_path = Path(
        get_input_value(
            inputs,
            "TARGET_FEATURE_SETS",
            str(GMT_DEFAULTS[0])
        )
    )

    if not gmt_path.exists():
        gmt_path = first_existing(GMT_DEFAULTS)

    mrna_path = Path(
        get_input_value(
            inputs,
            "MATCHED_MRNA_RESULTS",
            str(MRNA_DEFAULTS[0])
        )
    )

    if not mrna_path.exists():
        mrna_path = first_existing(MRNA_DEFAULTS)

    de_tables = list_de_tables()

    if not de_tables:
        raise SystemExit(
            "No DESeq2 result tables found under "
            "differential_mirna_expression_report."
        )

    target_map, issues = read_target_table(target_table)
    gene_sets = read_gmt(gmt_path)
    mrna_results = read_mrna_results(mrna_path)

    de_rows = []

    for table in de_tables:
        de_rows.extend(
            read_de_rows(
                table=table,
                padj_threshold=padj_threshold,
                log2fc_threshold=log2fc_threshold,
            )
        )

    target_rows, missing_target_mirnas = annotate_targets(
        de_rows,
        target_map,
    )

    if missing_target_mirnas:
        issues.append({
            "severity": "WARNING",
            "source": str(target_table),
            "row": "",
            "issue": (
                f"{len(missing_target_mirnas)} miRNAs had no target rows"
            ),
        })

    gene_summary_rows = summarize_target_genes(target_rows)
    enrichment_rows = enrichment(target_rows, gene_sets)
    inverse_rows = inverse_pairs(target_rows, mrna_results)

    summary = summary_rows(
        de_rows=de_rows,
        target_rows=target_rows,
        enrichment_rows=enrichment_rows,
        inverse_rows=inverse_rows,
    )

    write_tsv(
        TARGETS_OUT,
        target_rows,
        [
            "contrast",
            "mirna",
            "mirna_log2FoldChange",
            "mirna_pvalue",
            "mirna_padj",
            "mirna_regulation",
            "target_gene",
            "target_evidence",
        ],
    )

    write_tsv(
        GENE_SUMMARY_OUT,
        gene_summary_rows,
        [
            "contrast",
            "mirna_regulation",
            "target_gene",
            "targeting_mirna_count",
            "targeting_mirnas",
        ],
    )

    write_tsv(
        ENRICHMENT_OUT,
        enrichment_rows,
        [
            "contrast",
            "mirna_regulation",
            "gene_set",
            "description",
            "overlap_count",
            "group_target_count",
            "set_background_count",
            "background_target_count",
            "pvalue",
            "padj",
            "overlap_genes",
        ],
    )

    write_tsv(
        INVERSE_OUT,
        inverse_rows,
        [
            "contrast",
            "mirna",
            "target_gene",
            "mirna_regulation",
            "mirna_log2FoldChange",
            "mirna_padj",
            "mrna_log2FoldChange",
            "mrna_pvalue",
            "mrna_padj",
            "direction_relation",
        ],
    )

    write_tsv(
        SUMMARY_OUT,
        summary,
        [
            "contrast",
            "tested_mirnas",
            "regulated_mirnas",
            "target_rows",
            "unique_target_genes",
            "enriched_gene_sets",
            "inverse_mirna_mrna_pairs",
        ],
    )

    write_csv(
        ISSUES_OUT,
        issues,
        [
            "severity",
            "source",
            "row",
            "issue",
        ],
    )

    make_report(
        summary=summary,
        enrichment_rows=enrichment_rows,
        inverse_rows=inverse_rows,
        issues=issues,
    )

    manifest = {
        "target_table": str(target_table),
        "target_featuresets": "" if gmt_path is None else str(gmt_path),
        "matched_mrna_results": "" if mrna_path is None else str(mrna_path),
        "deseq2_result_tables": [
            {
                "contrast": table["contrast"],
                "path": str(table["path"]),
                "source": table["source"],
            }
            for table in de_tables
        ],
        "thresholds": {
            "padj_threshold": padj_threshold,
            "log2fc_threshold": log2fc_threshold,
        },
        "outputs": {
            "differential_mirna_targets": str(TARGETS_OUT),
            "target_gene_summary": str(GENE_SUMMARY_OUT),
            "target_featureset_enrichment": str(ENRICHMENT_OUT),
            "mirna_mrna_inverse_pairs": str(INVERSE_OUT),
            "summary": str(SUMMARY_OUT),
            "issues": str(ISSUES_OUT),
            "html_report": str(REPORT_OUT),
        },
    }

    with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print(f"Target enrichment completed for {len(de_tables)} contrast(s).")
    print(f"Annotated target rows: {len(target_rows)}")
    print(f"Gene-set enrichment rows: {len(enrichment_rows)}")
    print(f"Outputs written to: {OUTDIR}")


if __name__ == "__main__":
    main()