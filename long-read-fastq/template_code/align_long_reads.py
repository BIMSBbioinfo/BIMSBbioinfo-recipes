#!/usr/bin/env python3
# language: python

import csv
import json
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path


OUTDIR = Path("align_long_reads")
BAM_DIR = OUTDIR / "bam"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
BAM_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_THREADS = 2


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def parse_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        parsed = int(value)
        return parsed if parsed > 0 else default
    except Exception:
        return default


def safe_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = value.strip("_")
    return value or "sample"


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"Required table does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def split_preset_args(value):
    if isinstance(value, list):
        return [str(item) for item in value]

    if value is None:
        return ["-ax", "splice"]

    text = str(value).strip()
    if not text:
        return ["-ax", "splice"]

    return text.split()


def load_index_manifest():
    manifest_path = Path("build_longread_alignment_index/alignment_index_manifest.json")
    if not manifest_path.exists():
        raise SystemExit(f"Alignment index manifest not found: {manifest_path}")

    manifest = read_json(manifest_path)

    index_path = Path(str(manifest.get("index_path", "")))
    if not index_path.exists():
        raise SystemExit(f"minimap2 index file does not exist: {index_path}")

    preset_args = split_preset_args(manifest.get("alignment_preset_args", ["-ax", "splice"]))

    return manifest_path, manifest, index_path, preset_args


def parse_flagstat(path):
    metrics = {
        "total_reads": "",
        "primary_mapped_reads": "",
        "mapped_reads": "",
        "mapped_percent": "",
    }

    path = Path(path)
    if not path.exists():
        return metrics

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    for line in lines:
        if " in total " in line:
            metrics["total_reads"] = line.split("+", 1)[0].strip()
        elif " primary mapped " in line:
            metrics["primary_mapped_reads"] = line.split("+", 1)[0].strip()
            match = re.search(r"\(([^%]+)%", line)
            if match:
                metrics["mapped_percent"] = match.group(1)
        elif " mapped (" in line and "primary" not in line and metrics["mapped_reads"] == "":
            metrics["mapped_reads"] = line.split("+", 1)[0].strip()
            match = re.search(r"\(([^%]+)%", line)
            if match and metrics["mapped_percent"] == "":
                metrics["mapped_percent"] = match.group(1)

    return metrics


def run_alignment(sample, fastq_path, index_path, preset_args, threads, minimap2, samtools):
    sample_slug = safe_name(sample)
    bam_path = BAM_DIR / f"{sample_slug}.sorted.bam"
    bai_path = BAM_DIR / f"{sample_slug}.sorted.bam.bai"

    minimap2_log = LOGS_DIR / f"{sample_slug}.minimap2.stderr.log"
    samtools_sort_log = LOGS_DIR / f"{sample_slug}.samtools_sort.stderr.log"
    samtools_index_log = LOGS_DIR / f"{sample_slug}.samtools_index.stderr.log"
    flagstat_path = LOGS_DIR / f"{sample_slug}.flagstat.txt"

    minimap2_cmd = [
        minimap2,
        *preset_args,
        "-t",
        str(threads),
        str(index_path),
        str(fastq_path),
    ]

    samtools_sort_cmd = [
        samtools,
        "sort",
        "-@",
        str(max(1, threads - 1)),
        "-o",
        str(bam_path),
        "-",
    ]

    with minimap2_log.open("w", encoding="utf-8") as mm_log, samtools_sort_log.open("w", encoding="utf-8") as sort_log:
        mm_log.write("COMMAND:\n")
        mm_log.write(" ".join(minimap2_cmd))
        mm_log.write("\n\nSTDERR:\n")
        mm_log.flush()

        sort_log.write("COMMAND:\n")
        sort_log.write(" ".join(samtools_sort_cmd))
        sort_log.write("\n\nSTDERR:\n")
        sort_log.flush()

        minimap2_proc = subprocess.Popen(
            minimap2_cmd,
            stdout=subprocess.PIPE,
            stderr=mm_log,
            text=False,
        )

        sort_proc = subprocess.Popen(
            samtools_sort_cmd,
            stdin=minimap2_proc.stdout,
            stdout=subprocess.PIPE,
            stderr=sort_log,
            text=False,
        )

        if minimap2_proc.stdout is not None:
            minimap2_proc.stdout.close()

        sort_stdout, _ = sort_proc.communicate()
        minimap2_returncode = minimap2_proc.wait()
        sort_returncode = sort_proc.returncode

        if sort_stdout:
            sort_log.write("\n\nSTDOUT:\n")
            sort_log.write(sort_stdout.decode("utf-8", errors="replace"))

    if minimap2_returncode != 0:
        raise RuntimeError(f"minimap2 failed for sample {sample}. See {minimap2_log}")

    if sort_returncode != 0:
        raise RuntimeError(f"samtools sort failed for sample {sample}. See {samtools_sort_log}")

    if not bam_path.exists() or bam_path.stat().st_size == 0:
        raise RuntimeError(f"Sorted BAM was not created for sample {sample}: {bam_path}")

    index_cmd = [
        samtools,
        "index",
        str(bam_path),
    ]

    index_result = subprocess.run(
        index_cmd,
        text=True,
        capture_output=True,
    )

    with samtools_index_log.open("w", encoding="utf-8") as fh:
        fh.write("COMMAND:\n")
        fh.write(" ".join(index_cmd))
        fh.write("\n\nSTDOUT:\n")
        fh.write(index_result.stdout)
        fh.write("\n\nSTDERR:\n")
        fh.write(index_result.stderr)

    if index_result.returncode != 0:
        raise RuntimeError(f"samtools index failed for sample {sample}. See {samtools_index_log}")

    if not bai_path.exists():
        alt_bai = bam_path.with_suffix(bam_path.suffix + ".bai")
        if alt_bai.exists():
            bai_path = alt_bai
        else:
            raise RuntimeError(f"BAM index was not created for sample {sample}: {bai_path}")

    flagstat_cmd = [
        samtools,
        "flagstat",
        str(bam_path),
    ]

    flagstat_result = subprocess.run(
        flagstat_cmd,
        text=True,
        capture_output=True,
    )

    flagstat_path.write_text(
        "COMMAND:\n"
        + " ".join(flagstat_cmd)
        + "\n\nSTDOUT:\n"
        + flagstat_result.stdout
        + "\n\nSTDERR:\n"
        + flagstat_result.stderr,
        encoding="utf-8",
    )

    if flagstat_result.returncode != 0:
        raise RuntimeError(f"samtools flagstat failed for sample {sample}. See {flagstat_path}")

    flagstat_metrics = parse_flagstat(flagstat_path)

    return {
        "bam": str(bam_path),
        "bai": str(bai_path),
        "minimap2_log": str(minimap2_log),
        "samtools_sort_log": str(samtools_sort_log),
        "samtools_index_log": str(samtools_index_log),
        "flagstat": str(flagstat_path),
        **flagstat_metrics,
    }


input_json = read_json("input.json")
threads = parse_int(get_input_value(input_json, "THREADS", DEFAULT_THREADS), DEFAULT_THREADS)

minimap2 = shutil.which("minimap2")
samtools = shutil.which("samtools")

if minimap2 is None:
    raise SystemExit("Required executable not found: minimap2")

if samtools is None:
    raise SystemExit("Required executable not found: samtools")

manifest_path, index_manifest, index_path, preset_args = load_index_manifest()

sample_manifest_path = Path("filter_long_reads/filtered_reads_manifest.tsv")
_, sample_rows = read_tsv(sample_manifest_path)

required_cols = {"sample", "filtered_fastq"}
available_cols = set(sample_rows[0].keys()) if sample_rows else set()
missing_cols = required_cols - available_cols

if missing_cols:
    raise SystemExit(
        "Filtered reads manifest missing columns: " + ", ".join(sorted(missing_cols))
    )

if not sample_rows:
    raise SystemExit("Filtered reads manifest contains no samples.")

bam_rows = []
summary_rows = []
issue_rows = []

for row in sample_rows:
    sample = row["sample"].strip()
    fastq_path = Path(row["filtered_fastq"].strip())

    if not sample:
        issue_rows.append({
            "severity": "ERROR",
            "sample": "",
            "issue": "Filtered reads manifest contains a row without sample ID",
        })
        continue

    if not fastq_path.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Filtered FASTQ does not exist: {fastq_path}",
        })
        continue

    try:
        result = run_alignment(
            sample=sample,
            fastq_path=fastq_path,
            index_path=index_path,
            preset_args=preset_args,
            threads=threads,
            minimap2=minimap2,
            samtools=samtools,
        )

        bam_rows.append({
            "sample": sample,
            "bam": result["bam"],
            "bai": result["bai"],
            "filtered_fastq": str(fastq_path),
            "aligner": "minimap2",
            "index_path": str(index_path),
            "preset_args": " ".join(preset_args),
            "condition": row.get("condition", ""),
            "replicate": row.get("replicate", ""),
            "platform": row.get("platform", index_manifest.get("platform", "")),
            "read_type": row.get("read_type", index_manifest.get("read_type", "")),
            "single_end": "yes",
            "minimap2_log": result["minimap2_log"],
            "samtools_sort_log": result["samtools_sort_log"],
            "samtools_index_log": result["samtools_index_log"],
            "flagstat": result["flagstat"],
        })

        summary_rows.append({
            "sample": sample,
            "filtered_fastq": str(fastq_path),
            "bam": result["bam"],
            "total_reads": result.get("total_reads", ""),
            "mapped_reads": result.get("mapped_reads", ""),
            "primary_mapped_reads": result.get("primary_mapped_reads", ""),
            "mapped_percent": result.get("mapped_percent", ""),
            "status": "PASS",
        })

    except Exception as exc:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": str(exc),
        })

        summary_rows.append({
            "sample": sample,
            "filtered_fastq": str(fastq_path),
            "bam": "",
            "total_reads": "",
            "mapped_reads": "",
            "primary_mapped_reads": "",
            "mapped_percent": "",
            "status": "ERROR",
        })

bam_fields = [
    "sample",
    "bam",
    "bai",
    "filtered_fastq",
    "aligner",
    "index_path",
    "preset_args",
    "condition",
    "replicate",
    "platform",
    "read_type",
    "single_end",
    "minimap2_log",
    "samtools_sort_log",
    "samtools_index_log",
    "flagstat",
]

summary_fields = [
    "sample",
    "filtered_fastq",
    "bam",
    "total_reads",
    "mapped_reads",
    "primary_mapped_reads",
    "mapped_percent",
    "status",
]

write_tsv(OUTDIR / "bam_manifest.tsv", bam_rows, bam_fields)
write_tsv(OUTDIR / "alignment_summary.tsv", summary_rows, summary_fields)
write_tsv(
    OUTDIR / "alignment_parameters.tsv",
    [
        {"setting": "aligner", "value": "minimap2"},
        {"setting": "minimap2_path", "value": minimap2},
        {"setting": "samtools_path", "value": samtools},
        {"setting": "threads", "value": threads},
        {"setting": "index_manifest", "value": str(manifest_path)},
        {"setting": "index_path", "value": str(index_path)},
        {"setting": "preset_args", "value": " ".join(preset_args)},
    ],
    ["setting", "value"],
)

write_tsv(
    OUTDIR / "alignment_issues.tsv",
    issue_rows,
    ["severity", "sample", "issue"],
)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
pass_count = sum(1 for row in summary_rows if row["status"] == "PASS")

run_summary = {
    "status": "ERROR" if error_count else "PASS",
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "sample_count": len(sample_rows),
    "aligned_sample_count": pass_count,
    "error_count": error_count,
    "aligner": "minimap2",
    "index_path": str(index_path),
    "preset_args": preset_args,
    "threads": threads,
    "outputs": {
        "bam_manifest": str(OUTDIR / "bam_manifest.tsv"),
        "alignment_summary": str(OUTDIR / "alignment_summary.tsv"),
        "alignment_parameters": str(OUTDIR / "alignment_parameters.tsv"),
        "alignment_issues": str(OUTDIR / "alignment_issues.tsv"),
        "bam_dir": str(BAM_DIR),
    },
}

with (OUTDIR / "alignment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(run_summary, fh, indent=2)

rows_html = []
for row in summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{row['sample']}</td>"
        f"<td>{row['status']}</td>"
        f"<td>{row['total_reads']}</td>"
        f"<td>{row['mapped_reads']}</td>"
        f"<td>{row['primary_mapped_reads']}</td>"
        f"<td>{row['mapped_percent']}</td>"
        f"<td>{row['bam']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read alignment</title>
</head>
<body>
  <h1>Long-read alignment</h1>
  <ul>
    <li>Status: <code>{run_summary["status"]}</code></li>
    <li>Samples: <code>{run_summary["sample_count"]}</code></li>
    <li>Aligned samples: <code>{run_summary["aligned_sample_count"]}</code></li>
    <li>Aligner: <code>minimap2</code></li>
    <li>Preset arguments: <code>{" ".join(preset_args)}</code></li>
    <li>Index: <code>{index_path}</code></li>
  </ul>

  <h2>Per-sample alignment</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Status</th>
        <th>Total reads</th>
        <th>Mapped reads</th>
        <th>Primary mapped reads</th>
        <th>Mapped percent</th>
        <th>BAM</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="bam_manifest.tsv">bam_manifest.tsv</a></li>
    <li><a href="alignment_summary.tsv">alignment_summary.tsv</a></li>
    <li><a href="alignment_parameters.tsv">alignment_parameters.tsv</a></li>
    <li><a href="alignment_issues.tsv">alignment_issues.tsv</a></li>
    <li><a href="alignment_summary.json">alignment_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("Long-read alignment complete.")
print(f"Status: {run_summary['status']}")
print(f"Samples: {run_summary['sample_count']}")
print(f"Aligned samples: {run_summary['aligned_sample_count']}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"Long-read alignment failed for {error_count} sample(s). "
        f"See {OUTDIR / 'alignment_issues.tsv'}"
    )