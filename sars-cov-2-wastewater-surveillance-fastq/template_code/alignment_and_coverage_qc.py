#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
import statistics
import subprocess
from pathlib import Path


OUTDIR = Path("alignment_and_coverage_qc")
DEPTH_DIR = OUTDIR / "depth"
PLOTS_DIR = OUTDIR / "plots"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, DEPTH_DIR, PLOTS_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

SAMPLE_QC = OUTDIR / "sample_alignment_qc.tsv"
GENOME_COVERAGE = OUTDIR / "genome_coverage_summary.tsv"
TRACKED_SITE_COVERAGE = OUTDIR / "tracked_site_coverage.tsv"
GENE_COVERAGE = OUTDIR / "gene_coverage_summary.tsv"
LOW_COVERAGE_REGIONS = OUTDIR / "low_coverage_regions.tsv"
COVERAGE_QC_MANIFEST = OUTDIR / "coverage_qc_manifest.tsv"
ISSUES_CSV = OUTDIR / "alignment_and_coverage_qc_issues.csv"
SUMMARY_JSON = OUTDIR / "alignment_and_coverage_qc_summary.json"
BREADTH_PLOT = PLOTS_DIR / "coverage_breadth_summary.svg"
REPORT_HTML = OUTDIR / "report.html"

MIN_SITE_DEPTH = 10
MIN_GENOME_BREADTH_10X = 0.80


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


def parse_flagstat_text(text):
    metrics = {
        "total_reads": "",
        "mapped_reads": "",
        "mapped_percent": "",
        "properly_paired_reads": "",
        "properly_paired_percent": "",
    }

    for line in text.splitlines():
        stripped = line.strip()

        if " in total " in stripped:
            metrics["total_reads"] = stripped.split(" + ", 1)[0]

        elif " mapped (" in stripped and "primary mapped" not in stripped:
            metrics["mapped_reads"] = stripped.split(" + ", 1)[0]
            if "(" in stripped and "%" in stripped:
                metrics["mapped_percent"] = stripped.split("(", 1)[1].split("%", 1)[0]

        elif " properly paired (" in stripped:
            metrics["properly_paired_reads"] = stripped.split(" + ", 1)[0]
            if "(" in stripped and "%" in stripped:
                metrics["properly_paired_percent"] = stripped.split("(", 1)[1].split("%", 1)[0]

    return metrics


def to_int(value, default=0):
    try:
        if value in ("", None):
            return default
        return int(float(value))
    except (TypeError, ValueError):
        return default


def safe_mean(values):
    return round(sum(values) / len(values), 3) if values else ""


def safe_median(values):
    return round(statistics.median(values), 3) if values else ""


def pct(count, total):
    return round(count / total, 5) if total else ""


def load_reference_info():
    ref_summary = Path("check_sarscov2_reference_resources/reference_fasta_summary.tsv")
    if ref_summary.exists():
        rows = read_tsv(ref_summary)
        if rows:
            row = rows[0]
            return row.get("contig", ""), to_int(row.get("length"))

    manifest = Path("build_bwa_reference_index/bwa_reference_index_manifest.json")
    if manifest.exists():
        with manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        contigs = data.get("reference_summary", {}).get("contigs", [])
        if contigs:
            return contigs[0].get("contig", ""), to_int(contigs[0].get("length"))

    return "", 0


def load_sample_metadata():
    metadata = {}
    for path in [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    ]:
        if not path.exists():
            continue

        for row in read_tsv(path):
            sample = row.get("sample") or row.get("name") or row.get("sample_id")
            if sample:
                metadata[sample] = row

        if metadata:
            break

    return metadata


def load_tracked_sites():
    path = Path("check_sarscov2_reference_resources/tracked_mutation_sites.tsv")
    if not path.exists():
        return []

    rows = []
    for row in read_tsv(path):
        rows.append({
            "contig": row.get("contig", ""),
            "position_1based": to_int(row.get("position_1based")),
            "mutation_id": row.get("mutation_id", ""),
            "label": row.get("label", ""),
        })
    return rows


def load_gene_models():
    path = Path("check_sarscov2_reference_resources/gene_model_summary.tsv")
    if not path.exists():
        return []

    genes = []
    for row in read_tsv(path):
        genes.append({
            "gene": row.get("gene", ""),
            "start": to_int(row.get("start")),
            "end": to_int(row.get("end")),
            "length": to_int(row.get("length")),
        })
    return genes


def call_samtools_depth(samtools, bam, sample):
    depth_path = DEPTH_DIR / f"{sample}.depth.tsv"
    log_path = LOGS_DIR / f"{sample}.samtools_depth.log"

    result = run_command(
        [samtools, "depth", "-aa", "-d", "0", str(bam)],
        log_path,
    )

    if result.returncode != 0:
        return None, depth_path, log_path, result

    depths = {}
    depth_rows = []

    for raw in result.stdout.splitlines():
        parts = raw.split("\t")
        if len(parts) < 3:
            continue

        contig = parts[0]
        position = to_int(parts[1])
        depth = to_int(parts[2])

        depths[(contig, position)] = depth
        depth_rows.append({
            "sample": sample,
            "contig": contig,
            "position_1based": position,
            "depth": depth,
        })

    write_tsv(
        depth_path,
        depth_rows,
        ["sample", "contig", "position_1based", "depth"],
    )

    return depths, depth_path, log_path, result


def find_low_coverage_regions(sample, depths, contig, ref_length, threshold):
    rows = []
    start = None
    last = None

    for pos in range(1, ref_length + 1):
        depth = depths.get((contig, pos), 0)

        if depth < threshold:
            if start is None:
                start = pos
            last = pos
        else:
            if start is not None:
                rows.append({
                    "sample": sample,
                    "contig": contig,
                    "start_1based": start,
                    "end_1based": last,
                    "length": last - start + 1,
                    "threshold": threshold,
                })
                start = None
                last = None

    if start is not None:
        rows.append({
            "sample": sample,
            "contig": contig,
            "start_1based": start,
            "end_1based": last,
            "length": last - start + 1,
            "threshold": threshold,
        })

    return rows


def draw_sample_coverage_svg(path, sample, depths, contig, ref_length):
    values = [depths.get((contig, pos), 0) for pos in range(1, ref_length + 1)]
    if not values:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>", encoding="utf-8")
        return

    width = 1100
    height = 360
    left = 70
    right = 30
    top = 45
    bottom = 55
    plot_w = width - left - right
    plot_h = height - top - bottom
    max_depth = max(values + [1])

    step = max(1, len(values) // 900)
    points = []

    for index in range(0, len(values), step):
        pos = index + 1
        depth = values[index]
        x = left + (pos - 1) / max(ref_length - 1, 1) * plot_w
        y = top + plot_h - (depth / max_depth) * plot_h
        points.append(f"{x:.2f},{y:.2f}")

    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<rect width="100%" height="100%" fill="white"/>
<text x="20" y="28" font-family="Arial" font-size="20" font-weight="bold">Coverage depth: {html.escape(sample)}</text>
<line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#333"/>
<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#333"/>
<polyline points="{' '.join(points)}" fill="none" stroke="#3366AA" stroke-width="1.5"/>
<text x="{left}" y="{height - 20}" font-family="Arial" font-size="12">Genome position</text>
<text x="12" y="{top + 18}" font-family="Arial" font-size="12">Depth</text>
<text x="{left + plot_w - 100}" y="{height - 20}" font-family="Arial" font-size="12">{ref_length} bp</text>
<text x="{left + 5}" y="{top + 15}" font-family="Arial" font-size="12">max {max_depth}</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def draw_breadth_svg(path, rows):
    width = 1100
    height = 420
    left = 210
    right = 50
    top = 60
    row_h = 34
    gap = 12
    plot_w = width - left - right

    svg_h = top + max(1, len(rows)) * (row_h + gap) + 55

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{svg_h}" viewBox="0 0 {width} {svg_h}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="32" font-family="Arial" font-size="21" font-weight="bold">Genome breadth covered at >=10x</text>',
    ]

    for i, row in enumerate(rows):
        y = top + i * (row_h + gap)
        sample = row.get("sample", "")
        value = row.get("breadth_ge10x", 0)

        try:
            numeric = float(value)
        except (TypeError, ValueError):
            numeric = 0.0

        bar_w = plot_w * max(0.0, min(numeric, 1.0))
        color = "#2E7D32" if numeric >= MIN_GENOME_BREADTH_10X else "#C62828"

        svg.append(f'<text x="20" y="{y + 22}" font-family="Arial" font-size="13">{html.escape(sample)}</text>')
        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{row_h}" fill="#EEEEEE"/>')
        svg.append(f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{row_h}" fill="{color}"/>')
        svg.append(f'<text x="{left + plot_w + 8}" y="{y + 22}" font-family="Arial" font-size="12">{numeric:.3f}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


samtools = shutil.which("samtools")
issues = []

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: samtools",
    })

bam_manifest_path = Path("trim_artic_primers/primer_trimmed_bam_manifest.tsv")
if not bam_manifest_path.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(bam_manifest_path),
        "issue": "Primer-trimmed BAM manifest does not exist",
    })

reference_contig, reference_length = load_reference_info()
if not reference_contig or reference_length <= 0:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "check_sarscov2_reference_resources/reference_fasta_summary.tsv",
        "issue": "Could not determine SARS-CoV-2 reference contig and length",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Alignment and coverage QC setup failed. See {ISSUES_CSV}")

bam_rows = read_tsv(bam_manifest_path)
metadata = load_sample_metadata()
tracked_sites = load_tracked_sites()
gene_models = load_gene_models()

sample_qc_rows = []
genome_rows = []
tracked_site_rows = []
gene_rows = []
low_coverage_rows = []
manifest_rows = []

for row in bam_rows:
    sample = (row.get("sample") or "").strip()
    bam = Path((row.get("primer_trimmed_bam") or row.get("bam") or "").strip())

    if not sample:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "file": str(bam_manifest_path),
            "issue": "BAM manifest row has empty sample name",
        })
        continue

    if not bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(bam),
            "issue": "Primer-trimmed BAM does not exist",
        })
        continue

    flagstat_log = LOGS_DIR / f"{sample}.flagstat.log"
    idxstats_log = LOGS_DIR / f"{sample}.idxstats.log"

    flagstat_result = run_command([samtools, "flagstat", str(bam)], flagstat_log)
    idxstats_result = run_command([samtools, "idxstats", str(bam)], idxstats_log)

    flagstat_metrics = parse_flagstat_text(flagstat_result.stdout)

    idxstats_mapped = ""
    idxstats_unmapped = ""
    if idxstats_result.returncode == 0:
        for line in idxstats_result.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) >= 4 and parts[0] == reference_contig:
                idxstats_mapped = to_int(parts[2])
                idxstats_unmapped = to_int(parts[3])

    depths, depth_path, depth_log, depth_result = call_samtools_depth(samtools, bam, sample)

    if depth_result.returncode != 0 or depths is None:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(bam),
            "issue": f"samtools depth failed. See {depth_log}",
        })
        continue

    coverage_values = [
        depths.get((reference_contig, position), 0)
        for position in range(1, reference_length + 1)
    ]

    if not coverage_values:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(bam),
            "issue": "No depth values were generated",
        })
        continue

    covered_ge1 = sum(1 for value in coverage_values if value >= 1)
    covered_ge10 = sum(1 for value in coverage_values if value >= 10)
    covered_ge20 = sum(1 for value in coverage_values if value >= 20)
    covered_ge50 = sum(1 for value in coverage_values if value >= 50)

    genome_row = {
        "sample": sample,
        "contig": reference_contig,
        "reference_length": reference_length,
        "mean_depth": safe_mean(coverage_values),
        "median_depth": safe_median(coverage_values),
        "min_depth": min(coverage_values),
        "max_depth": max(coverage_values),
        "bases_ge1x": covered_ge1,
        "bases_ge10x": covered_ge10,
        "bases_ge20x": covered_ge20,
        "bases_ge50x": covered_ge50,
        "breadth_ge1x": pct(covered_ge1, reference_length),
        "breadth_ge10x": pct(covered_ge10, reference_length),
        "breadth_ge20x": pct(covered_ge20, reference_length),
        "breadth_ge50x": pct(covered_ge50, reference_length),
    }
    genome_rows.append(genome_row)

    if genome_row["breadth_ge10x"] != "" and genome_row["breadth_ge10x"] < MIN_GENOME_BREADTH_10X:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(bam),
            "issue": f"Genome breadth at >=10x is below {MIN_GENOME_BREADTH_10X}",
        })

    for site in tracked_sites:
        depth = depths.get((site["contig"] or reference_contig, site["position_1based"]), 0)
        tracked_site_rows.append({
            "sample": sample,
            "contig": site["contig"] or reference_contig,
            "position_1based": site["position_1based"],
            "mutation_id": site["mutation_id"],
            "label": site["label"],
            "depth": depth,
            "passes_min_depth": "yes" if depth >= MIN_SITE_DEPTH else "no",
        })

    if tracked_sites:
        passed_sites = sum(
            1
            for site in tracked_sites
            if depths.get((site["contig"] or reference_contig, site["position_1based"]), 0) >= MIN_SITE_DEPTH
        )
        tracked_fraction = pct(passed_sites, len(tracked_sites))
    else:
        passed_sites = ""
        tracked_fraction = ""

    for gene in gene_models:
        start = max(1, gene["start"])
        end = min(reference_length, gene["end"])

        values = [
            depths.get((reference_contig, position), 0)
            for position in range(start, end + 1)
        ]

        gene_rows.append({
            "sample": sample,
            "gene": gene["gene"],
            "start": start,
            "end": end,
            "length": len(values),
            "mean_depth": safe_mean(values),
            "median_depth": safe_median(values),
            "min_depth": min(values) if values else "",
            "max_depth": max(values) if values else "",
            "breadth_ge10x": pct(sum(1 for value in values if value >= 10), len(values)),
            "breadth_ge20x": pct(sum(1 for value in values if value >= 20), len(values)),
        })

    low_coverage_rows.extend(
        find_low_coverage_regions(sample, depths, reference_contig, reference_length, MIN_SITE_DEPTH)
    )

    sample_meta = metadata.get(sample, {})
    sample_qc_rows.append({
        "sample": sample,
        "collection_date": sample_meta.get("collection_date", sample_meta.get("date", "")),
        "location_name": sample_meta.get("location_name", sample_meta.get("location", "")),
        "bam": str(bam),
        "mapped_reads": flagstat_metrics.get("mapped_reads", ""),
        "mapped_percent": flagstat_metrics.get("mapped_percent", ""),
        "properly_paired_reads": flagstat_metrics.get("properly_paired_reads", ""),
        "properly_paired_percent": flagstat_metrics.get("properly_paired_percent", ""),
        "idxstats_mapped_to_reference": idxstats_mapped,
        "idxstats_unmapped": idxstats_unmapped,
        "mean_depth": genome_row["mean_depth"],
        "median_depth": genome_row["median_depth"],
        "breadth_ge10x": genome_row["breadth_ge10x"],
        "breadth_ge20x": genome_row["breadth_ge20x"],
        "tracked_sites_passing_10x": passed_sites,
        "tracked_sites_total": len(tracked_sites),
        "tracked_sites_passing_fraction": tracked_fraction,
    })

    coverage_plot = PLOTS_DIR / f"{sample}.coverage.svg"
    draw_sample_coverage_svg(coverage_plot, sample, depths, reference_contig, reference_length)

    manifest_rows.append({
        "sample": sample,
        "primer_trimmed_bam": str(bam),
        "depth_table": str(depth_path),
        "coverage_plot": str(coverage_plot),
        "mean_depth": genome_row["mean_depth"],
        "breadth_ge10x": genome_row["breadth_ge10x"],
        "tracked_sites_passing_fraction": tracked_fraction,
    })

draw_breadth_svg(BREADTH_PLOT, genome_rows)

write_tsv(
    SAMPLE_QC,
    sample_qc_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "bam",
        "mapped_reads",
        "mapped_percent",
        "properly_paired_reads",
        "properly_paired_percent",
        "idxstats_mapped_to_reference",
        "idxstats_unmapped",
        "mean_depth",
        "median_depth",
        "breadth_ge10x",
        "breadth_ge20x",
        "tracked_sites_passing_10x",
        "tracked_sites_total",
        "tracked_sites_passing_fraction",
    ],
)

write_tsv(
    GENOME_COVERAGE,
    genome_rows,
    [
        "sample",
        "contig",
        "reference_length",
        "mean_depth",
        "median_depth",
        "min_depth",
        "max_depth",
        "bases_ge1x",
        "bases_ge10x",
        "bases_ge20x",
        "bases_ge50x",
        "breadth_ge1x",
        "breadth_ge10x",
        "breadth_ge20x",
        "breadth_ge50x",
    ],
)

write_tsv(
    TRACKED_SITE_COVERAGE,
    tracked_site_rows,
    [
        "sample",
        "contig",
        "position_1based",
        "mutation_id",
        "label",
        "depth",
        "passes_min_depth",
    ],
)

write_tsv(
    GENE_COVERAGE,
    gene_rows,
    [
        "sample",
        "gene",
        "start",
        "end",
        "length",
        "mean_depth",
        "median_depth",
        "min_depth",
        "max_depth",
        "breadth_ge10x",
        "breadth_ge20x",
    ],
)

write_tsv(
    LOW_COVERAGE_REGIONS,
    low_coverage_rows,
    [
        "sample",
        "contig",
        "start_1based",
        "end_1based",
        "length",
        "threshold",
    ],
)

write_tsv(
    COVERAGE_QC_MANIFEST,
    manifest_rows,
    [
        "sample",
        "primer_trimmed_bam",
        "depth_table",
        "coverage_plot",
        "mean_depth",
        "breadth_ge10x",
        "tracked_sites_passing_fraction",
    ],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "sample", "file", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

summary = {
    "status": status,
    "sample_count": len(bam_rows),
    "processed_samples": len(sample_qc_rows),
    "reference_contig": reference_contig,
    "reference_length": reference_length,
    "tracked_site_count": len(tracked_sites),
    "gene_count": len(gene_models),
    "min_site_depth": MIN_SITE_DEPTH,
    "min_genome_breadth_10x": MIN_GENOME_BREADTH_10X,
    "warnings": warning_count,
    "errors": error_count,
    "samtools": samtools,
    "outputs": {
        "sample_alignment_qc": str(SAMPLE_QC),
        "genome_coverage_summary": str(GENOME_COVERAGE),
        "tracked_site_coverage": str(TRACKED_SITE_COVERAGE),
        "gene_coverage_summary": str(GENE_COVERAGE),
        "low_coverage_regions": str(LOW_COVERAGE_REGIONS),
        "coverage_qc_manifest": str(COVERAGE_QC_MANIFEST),
        "coverage_breadth_plot": str(BREADTH_PLOT),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in sample_qc_rows:
    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row.get('sample', '')))}</td>"
        f"<td>{html.escape(str(row.get('location_name', '')))}</td>"
        f"<td>{html.escape(str(row.get('mean_depth', '')))}</td>"
        f"<td>{html.escape(str(row.get('breadth_ge10x', '')))}</td>"
        f"<td>{html.escape(str(row.get('tracked_sites_passing_fraction', '')))}</td>"
        "</tr>"
    )

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 alignment and coverage QC</title>
</head>
<body>
  <h1>SARS-CoV-2 alignment and coverage QC</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Input samples: <code>{len(bam_rows)}</code></li>
    <li>Processed samples: <code>{len(sample_qc_rows)}</code></li>
    <li>Reference contig: <code>{html.escape(reference_contig)}</code></li>
    <li>Reference length: <code>{reference_length}</code></li>
    <li>Tracked mutation sites: <code>{len(tracked_sites)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Coverage Breadth</h2>
  <p><img src="plots/coverage_breadth_summary.svg" alt="Coverage breadth summary" width="950"></p>

  <h2>Sample QC</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Sample</th>
      <th>Location</th>
      <th>Mean depth</th>
      <th>Breadth >=10x</th>
      <th>Tracked sites >=10x</th>
    </tr>
    {''.join(sample_table_rows)}
  </table>

  <h2>Output Files</h2>
  <ul>
    <li><a href="sample_alignment_qc.tsv">sample_alignment_qc.tsv</a></li>
    <li><a href="genome_coverage_summary.tsv">genome_coverage_summary.tsv</a></li>
    <li><a href="tracked_site_coverage.tsv">tracked_site_coverage.tsv</a></li>
    <li><a href="gene_coverage_summary.tsv">gene_coverage_summary.tsv</a></li>
    <li><a href="low_coverage_regions.tsv">low_coverage_regions.tsv</a></li>
    <li><a href="coverage_qc_manifest.tsv">coverage_qc_manifest.tsv</a></li>
    <li><a href="alignment_and_coverage_qc_issues.csv">alignment_and_coverage_qc_issues.csv</a></li>
    <li><a href="alignment_and_coverage_qc_summary.json">alignment_and_coverage_qc_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 alignment and coverage QC complete.")
print(f"Status: {status}")
print(f"Input samples: {len(bam_rows)}")
print(f"Processed samples: {len(sample_qc_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 alignment and coverage QC failed. See {ISSUES_CSV}")