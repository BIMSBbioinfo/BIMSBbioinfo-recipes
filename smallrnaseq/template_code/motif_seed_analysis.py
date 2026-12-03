#!/usr/bin/env python3

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("motif_seed_analysis")
OUTDIR.mkdir(parents=True, exist_ok=True)

REFERENCE_FASTAS = [
    Path("prepare_mirna_reference/mature_mirna_filtered.fa"),
    Path("input/reference/mature.fa"),
]

DE_DIR = Path("differential_mirna_expression_report")
DE_SUMMARY_CANDIDATES = [
    DE_DIR / "differential_mirna_summary.tsv",
    DE_DIR / "differential_expression_summary.tsv",
]

REFERENCE_CATALOG = OUTDIR / "reference_seed_catalog.tsv"
ANNOTATED_DE = OUTDIR / "annotated_differential_mirnas.tsv"
SEED_SUMMARY = OUTDIR / "seed_group_summary.tsv"
SEED_ENRICHMENT = OUTDIR / "seed_enrichment.tsv"
FIRST_BASE_SUMMARY = OUTDIR / "first_base_summary.tsv"
POSITION_COMPOSITION = OUTDIR / "position_base_composition.tsv"
SUMMARY_PATH = OUTDIR / "motif_seed_analysis_summary.tsv"
ISSUES_PATH = OUTDIR / "motif_seed_analysis_issues.csv"
REPORT_PATH = OUTDIR / "report.html"
MANIFEST_PATH = OUTDIR / "motif_seed_analysis_manifest.json"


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


def first_existing(paths, label):
    for path in paths:
        if path.exists():
            return path

    raise SystemExit(
        f"{label} not found. Tried: " +
        ", ".join(str(path) for path in paths)
    )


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


def read_fasta(path):
    records = {}
    current = None
    chunks = []

    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current is not None:
                    records[current] = "".join(chunks).upper().replace("U", "T")

                current = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)

    if current is not None:
        records[current] = "".join(chunks).upper().replace("U", "T")

    if not records:
        raise SystemExit(f"No FASTA records found in {path}")

    return records


def seed_6mer(seq):
    if len(seq) >= 7:
        return seq[1:7]
    return ""


def seed_7mer(seq):
    if len(seq) >= 8:
        return seq[1:8]
    return ""


def seed_8mer(seq):
    if len(seq) >= 8:
        return seq[0:8]
    return ""


def gc_percent(seq):
    if not seq:
        return ""

    gc = sum(1 for base in seq if base in ("G", "C"))
    return f"{100.0 * gc / len(seq):.3f}"


def list_de_result_tables():
    tables = []

    for summary_path in DE_SUMMARY_CANDIDATES:
        if not summary_path.exists():
            continue

        with summary_path.open("r", encoding="utf-8-sig", newline="") as fh:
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

                contrast = ""
                if contrast_col is not None:
                    contrast = (row.get(contrast_col) or "").strip()

                path = Path(result_path)

                if not path.exists():
                    path = Path(result_path.replace("\\", "/"))

                if not path.exists():
                    continue

                if not contrast:
                    contrast = path.parent.name

                tables.append({
                    "contrast": contrast,
                    "path": path,
                    "source": str(summary_path),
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


def classify_regulation(log2fc, padj, padj_threshold, log2fc_threshold):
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


def read_de_results(table, reference, padj_threshold, log2fc_threshold):
    contrast = table["contrast"]
    path = table["path"]

    rows = []
    issues = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        feature_col = find_col(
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
            ["pvalue", "p_value", "p.val", "pval"]
        )

        padj_col = find_col(
            reader.fieldnames,
            ["padj", "fdr", "qvalue", "q_value", "adj_pvalue"]
        )

        if feature_col is None:
            raise SystemExit(f"No miRNA feature column found in {path}")

        if log2fc_col is None:
            raise SystemExit(f"No log2 fold-change column found in {path}")

        if padj_col is None:
            raise SystemExit(f"No adjusted p-value column found in {path}")

        for row in reader:
            mirna = (row.get(feature_col) or "").strip()

            if not mirna:
                continue

            log2fc = parse_float(row.get(log2fc_col))
            pvalue = parse_float(row.get(pvalue_col)) if pvalue_col else None
            padj = parse_float(row.get(padj_col))

            seq = reference.get(mirna)

            if seq is None:
                issues.append({
                    "contrast": contrast,
                    "feature_id": mirna,
                    "severity": "WARNING",
                    "issue": "miRNA was not found in the mature reference",
                })
                seq = ""

            regulation = classify_regulation(
                log2fc=log2fc,
                padj=padj,
                padj_threshold=padj_threshold,
                log2fc_threshold=log2fc_threshold,
            )

            rows.append({
                "contrast": contrast,
                "feature_id": mirna,
                "sequence": seq,
                "length": len(seq) if seq else "",
                "first_base": seq[0] if seq else "",
                "seed_6mer_2_7": seed_6mer(seq),
                "seed_7mer_2_8": seed_7mer(seq),
                "seed_8mer_1_8": seed_8mer(seq),
                "gc_percent": gc_percent(seq),
                "log2FoldChange": "" if log2fc is None else log2fc,
                "pvalue": "" if pvalue is None else pvalue,
                "padj": "" if padj is None else padj,
                "regulation": regulation,
            })

    return rows, issues


def hypergeom_sf(k, K, n, N):
    if N <= 0 or n <= 0 or K <= 0 or k <= 0:
        return 1.0

    max_i = min(K, n)
    denominator = math.comb(N, n)

    if denominator == 0:
        return 1.0

    total = 0

    for i in range(k, max_i + 1):
        if n - i > N - K:
            continue

        total += math.comb(K, i) * math.comb(N - K, n - i)

    return min(1.0, total / denominator)


def bh_adjust(pvalues):
    indexed = [
        (i, p)
        for i, p in enumerate(pvalues)
        if p is not None
    ]

    adjusted = [None for _ in pvalues]

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    running = 1.0

    for rank_from_end, (idx, pvalue) in enumerate(reversed(indexed), start=1):
        rank = m - rank_from_end + 1
        value = min(running, pvalue * m / rank)
        running = value
        adjusted[idx] = value

    return adjusted


def summarize_seed_groups(rows):
    grouped = defaultdict(list)

    for row in rows:
        seed = row["seed_7mer_2_8"]

        if not seed:
            continue

        key = (
            row["contrast"],
            row["regulation"],
            seed,
        )

        grouped[key].append(row)

    out = []

    for key, values in sorted(grouped.items()):
        contrast, regulation, seed = key
        log2fc_values = [
            float(row["log2FoldChange"])
            for row in values
            if row["log2FoldChange"] != ""
        ]

        mean_log2fc = ""

        if log2fc_values:
            mean_log2fc = sum(log2fc_values) / len(log2fc_values)

        out.append({
            "contrast": contrast,
            "regulation": regulation,
            "seed_7mer_2_8": seed,
            "mirna_count": len(values),
            "mean_log2FoldChange": (
                "" if mean_log2fc == "" else f"{mean_log2fc:.6g}"
            ),
            "mirnas": ",".join(row["feature_id"] for row in values),
        })

    return out


def seed_enrichment(rows):
    out = []

    by_contrast = defaultdict(list)

    for row in rows:
        if row["sequence"]:
            by_contrast[row["contrast"]].append(row)

    test_groups = [
        "upregulated",
        "downregulated",
        "significant_low_fc",
    ]

    for contrast, contrast_rows in sorted(by_contrast.items()):
        background = [
            row for row in contrast_rows
            if row["padj"] != "" and row["seed_7mer_2_8"]
        ]

        N = len(background)

        if N == 0:
            continue

        all_seeds = sorted({row["seed_7mer_2_8"] for row in background})

        for regulation in test_groups:
            group = [
                row for row in background
                if row["regulation"] == regulation
            ]

            n = len(group)

            if n == 0:
                continue

            seed_to_group = Counter(row["seed_7mer_2_8"] for row in group)
            seed_to_background = Counter(
                row["seed_7mer_2_8"] for row in background
            )

            pvalues = []
            pending = []

            for seed in all_seeds:
                k = seed_to_group.get(seed, 0)
                K = seed_to_background.get(seed, 0)

                if k == 0:
                    continue

                pvalue = hypergeom_sf(k=k, K=K, n=n, N=N)

                pending.append({
                    "contrast": contrast,
                    "regulation": regulation,
                    "seed_7mer_2_8": seed,
                    "group_seed_count": k,
                    "group_total": n,
                    "background_seed_count": K,
                    "background_total": N,
                    "pvalue": pvalue,
                    "group_mirnas": ",".join(
                        row["feature_id"]
                        for row in group
                        if row["seed_7mer_2_8"] == seed
                    ),
                })

                pvalues.append(pvalue)

            padj_values = bh_adjust(pvalues)

            for row, padj in zip(pending, padj_values):
                row["padj"] = padj
                row["pvalue"] = f"{row['pvalue']:.6g}"
                row["padj"] = "" if padj is None else f"{padj:.6g}"
                out.append(row)

    out.sort(
        key=lambda row: (
            row["contrast"],
            row["regulation"],
            float(row["padj"]) if row["padj"] != "" else 1.0,
            row["seed_7mer_2_8"],
        )
    )

    return out


def first_base_summary(rows):
    grouped = defaultdict(Counter)

    for row in rows:
        if not row["sequence"]:
            continue

        key = (
            row["contrast"],
            row["regulation"],
        )

        grouped[key][row["first_base"]] += 1

    out = []

    for key, counts in sorted(grouped.items()):
        contrast, regulation = key
        total = sum(counts.values())

        for base in ["A", "C", "G", "T", "N"]:
            count = counts.get(base, 0)
            percent = 0.0

            if total > 0:
                percent = 100.0 * count / total

            out.append({
                "contrast": contrast,
                "regulation": regulation,
                "base": base,
                "count": count,
                "total": total,
                "percent": f"{percent:.3f}",
            })

    return out


def position_composition(rows):
    grouped = defaultdict(Counter)
    max_len = 0

    for row in rows:
        seq = row["sequence"]

        if not seq:
            continue

        max_len = max(max_len, len(seq))

        for pos, base in enumerate(seq, start=1):
            key = (
                row["contrast"],
                row["regulation"],
                pos,
            )

            grouped[key][base] += 1

    out = []

    for key, counts in sorted(grouped.items()):
        contrast, regulation, pos = key
        total = sum(counts.values())

        for base in ["A", "C", "G", "T", "N"]:
            count = counts.get(base, 0)
            percent = 0.0

            if total > 0:
                percent = 100.0 * count / total

            out.append({
                "contrast": contrast,
                "regulation": regulation,
                "position": pos,
                "base": base,
                "count": count,
                "total": total,
                "percent": f"{percent:.3f}",
            })

    return out


def reference_catalog(reference):
    rows = []

    for mirna, seq in sorted(reference.items()):
        rows.append({
            "feature_id": mirna,
            "sequence": seq,
            "length": len(seq),
            "first_base": seq[0] if seq else "",
            "seed_6mer_2_7": seed_6mer(seq),
            "seed_7mer_2_8": seed_7mer(seq),
            "seed_8mer_1_8": seed_8mer(seq),
            "gc_percent": gc_percent(seq),
        })

    return rows


def summarize_analysis(rows, tables):
    out = []

    by_contrast = defaultdict(list)

    for row in rows:
        by_contrast[row["contrast"]].append(row)

    for table in tables:
        contrast = table["contrast"]
        values = by_contrast.get(contrast, [])

        counts = Counter(row["regulation"] for row in values)

        out.append({
            "contrast": contrast,
            "result_table": str(table["path"]),
            "total_mirnas": len(values),
            "upregulated": counts.get("upregulated", 0),
            "downregulated": counts.get("downregulated", 0),
            "significant_low_fc": counts.get("significant_low_fc", 0),
            "not_significant": counts.get("not_significant", 0),
            "not_tested": counts.get("not_tested", 0),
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


def make_report(summary_rows, enrichment_rows, issue_rows):
    summary_tr = []

    for row in summary_rows:
        summary_tr.append(
            "<tr>"
            f"<td>{html.escape(str(row['contrast']))}</td>"
            f"<td>{html.escape(str(row['total_mirnas']))}</td>"
            f"<td>{html.escape(str(row['upregulated']))}</td>"
            f"<td>{html.escape(str(row['downregulated']))}</td>"
            f"<td>{html.escape(str(row['significant_low_fc']))}</td>"
            "</tr>"
        )

    top_tr = []

    for row in enrichment_rows[:20]:
        top_tr.append(
            "<tr>"
            f"<td>{html.escape(str(row['contrast']))}</td>"
            f"<td>{html.escape(str(row['regulation']))}</td>"
            f"<td>{html.escape(str(row['seed_7mer_2_8']))}</td>"
            f"<td>{html.escape(str(row['group_seed_count']))}</td>"
            f"<td>{html.escape(str(row['background_seed_count']))}</td>"
            f"<td>{html.escape(str(row['padj']))}</td>"
            "</tr>"
        )

    issue_items = []

    for issue in issue_rows:
        issue_items.append(
            "<li>"
            f"{html.escape(issue['severity'])}: "
            f"{html.escape(issue['feature_id'])} - "
            f"{html.escape(issue['issue'])}"
            "</li>"
        )

    if not issue_items:
        issue_items.append("<li>No issues detected.</li>")

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>miRNA motif and seed analysis</title>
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
  <h1>miRNA motif and seed analysis</h1>

  <h2>Differential miRNA Summary</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Total miRNAs</th>
        <th>Upregulated</th>
        <th>Downregulated</th>
        <th>Significant low fold-change</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_tr)}
    </tbody>
  </table>

  <h2>Top Seed Enrichment Rows</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Group</th>
        <th>Seed 2-8</th>
        <th>Group count</th>
        <th>Background count</th>
        <th>Adjusted p-value</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_tr)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <ul>
    {''.join(issue_items)}
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="reference_seed_catalog.tsv">Reference seed catalog</a></li>
    <li><a href="annotated_differential_mirnas.tsv">Annotated DE miRNAs</a></li>
    <li><a href="seed_group_summary.tsv">Seed group summary</a></li>
    <li><a href="seed_enrichment.tsv">Seed enrichment</a></li>
    <li><a href="first_base_summary.tsv">First-base summary</a></li>
    <li><a href="position_base_composition.tsv">Position base composition</a></li>
    <li><a href="motif_seed_analysis_summary.tsv">Analysis summary</a></li>
    <li><a href="motif_seed_analysis_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

    REPORT_PATH.write_text(html_text, encoding="utf-8")


def main():
    inputs = load_inputs()

    padj_threshold = float(
        get_input_value(inputs, "PADJ_THRESHOLD", 0.05)
    )

    log2fc_threshold = float(
        get_input_value(inputs, "LOG2FC_THRESHOLD", 1.0)
    )

    reference_path = first_existing(
        REFERENCE_FASTAS,
        "Prepared mature miRNA reference"
    )

    reference = read_fasta(reference_path)
    de_tables = list_de_result_tables()

    if not de_tables:
        raise SystemExit(
            "No DESeq2 result tables found under "
            "differential_mirna_expression_report."
        )

    catalog_rows = reference_catalog(reference)

    all_de_rows = []
    all_issues = []

    for table in de_tables:
        rows, issues = read_de_results(
            table=table,
            reference=reference,
            padj_threshold=padj_threshold,
            log2fc_threshold=log2fc_threshold,
        )

        all_de_rows.extend(rows)
        all_issues.extend(issues)

    seed_summary_rows = summarize_seed_groups(all_de_rows)
    enrichment_rows = seed_enrichment(all_de_rows)
    first_base_rows = first_base_summary(all_de_rows)
    position_rows = position_composition(all_de_rows)
    summary_rows = summarize_analysis(all_de_rows, de_tables)

    write_tsv(
        REFERENCE_CATALOG,
        catalog_rows,
        [
            "feature_id",
            "sequence",
            "length",
            "first_base",
            "seed_6mer_2_7",
            "seed_7mer_2_8",
            "seed_8mer_1_8",
            "gc_percent",
        ],
    )

    write_tsv(
        ANNOTATED_DE,
        all_de_rows,
        [
            "contrast",
            "feature_id",
            "sequence",
            "length",
            "first_base",
            "seed_6mer_2_7",
            "seed_7mer_2_8",
            "seed_8mer_1_8",
            "gc_percent",
            "log2FoldChange",
            "pvalue",
            "padj",
            "regulation",
        ],
    )

    write_tsv(
        SEED_SUMMARY,
        seed_summary_rows,
        [
            "contrast",
            "regulation",
            "seed_7mer_2_8",
            "mirna_count",
            "mean_log2FoldChange",
            "mirnas",
        ],
    )

    write_tsv(
        SEED_ENRICHMENT,
        enrichment_rows,
        [
            "contrast",
            "regulation",
            "seed_7mer_2_8",
            "group_seed_count",
            "group_total",
            "background_seed_count",
            "background_total",
            "pvalue",
            "padj",
            "group_mirnas",
        ],
    )

    write_tsv(
        FIRST_BASE_SUMMARY,
        first_base_rows,
        [
            "contrast",
            "regulation",
            "base",
            "count",
            "total",
            "percent",
        ],
    )

    write_tsv(
        POSITION_COMPOSITION,
        position_rows,
        [
            "contrast",
            "regulation",
            "position",
            "base",
            "count",
            "total",
            "percent",
        ],
    )

    write_tsv(
        SUMMARY_PATH,
        summary_rows,
        [
            "contrast",
            "result_table",
            "total_mirnas",
            "upregulated",
            "downregulated",
            "significant_low_fc",
            "not_significant",
            "not_tested",
        ],
    )

    write_csv(
        ISSUES_PATH,
        all_issues,
        [
            "contrast",
            "feature_id",
            "severity",
            "issue",
        ],
    )

    make_report(
        summary_rows=summary_rows,
        enrichment_rows=enrichment_rows,
        issue_rows=all_issues,
    )

    manifest = {
        "reference_fasta": str(reference_path),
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
            "reference_seed_catalog": str(REFERENCE_CATALOG),
            "annotated_differential_mirnas": str(ANNOTATED_DE),
            "seed_group_summary": str(SEED_SUMMARY),
            "seed_enrichment": str(SEED_ENRICHMENT),
            "first_base_summary": str(FIRST_BASE_SUMMARY),
            "position_base_composition": str(POSITION_COMPOSITION),
            "summary": str(SUMMARY_PATH),
            "issues": str(ISSUES_PATH),
            "html_report": str(REPORT_PATH),
        },
    }

    with MANIFEST_PATH.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print(
        "Motif and seed analysis completed for "
        f"{len(de_tables)} contrast(s)."
    )
    print(f"Reference miRNAs: {len(reference)}")
    print(f"Annotated DE rows: {len(all_de_rows)}")
    print(f"Outputs written to: {OUTDIR}")


if __name__ == "__main__":
    main()