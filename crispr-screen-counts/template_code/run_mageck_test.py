#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("run_mageck_test")
CONTRAST_DIR = OUTDIR / "contrasts"
LOG_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
CONTRAST_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = Path("prepare_mageck_input/mageck_command_manifest.tsv")
MAGECK_ENV = Path("/home/francesco/.rolv/envs/mageck_py312")


def read_tsv(path):
    if not path.exists():
        raise SystemExit(f"Required manifest not found: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Manifest has no header: {path}")
        return list(reader.fieldnames), [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def split_samples(value):
    value = (value or "").replace(";", ",")
    return [item.strip() for item in value.split(",") if item.strip()]


def clean_label(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    result = "".join(cleaned).strip("_")
    return result or "contrast"


if not MAGECK_ENV.exists():
    raise SystemExit(
        "MAGeCK env does not exist: "
        + str(MAGECK_ENV)
        + ". Create it with: mamba create -y -p "
        + str(MAGECK_ENV)
        + " -c conda-forge -c bioconda python=3.12 mageck"
    )

conda_path = shutil.which("conda") or shutil.which("mamba")
if conda_path is None:
    raise SystemExit("Required executable not found: conda or mamba")

version_check = subprocess.run(
    [
        conda_path,
        "run",
        "-p",
        str(MAGECK_ENV),
        "mageck",
        "--version"
    ],
    text=True,
    capture_output=True
)

if version_check.returncode != 0:
    raise SystemExit(
        "MAGeCK is not runnable in "
        + str(MAGECK_ENV)
        + "\nSTDOUT:\n"
        + version_check.stdout
        + "\nSTDERR:\n"
        + version_check.stderr
    )

fields, rows = read_tsv(MANIFEST_PATH)

required_cols = {
    "contrast_name",
    "safe_contrast_name",
    "method",
    "normalization",
    "treatment_samples",
    "control_samples",
    "count_table"
}

missing_cols = required_cols - set(fields)
if missing_cols:
    raise SystemExit(
        "MAGeCK command manifest missing columns: "
        + ", ".join(sorted(missing_cols))
    )

if not rows:
    raise SystemExit("MAGeCK command manifest contains no contrasts.")

run_rows = []
failed = []

for row in rows:
    contrast_name = row["contrast_name"]
    safe_name = row.get("safe_contrast_name") or clean_label(contrast_name)
    method = row.get("method", "test")
    normalization = row.get("normalization", "median") or "median"
    treatment_samples = split_samples(row.get("treatment_samples", ""))
    control_samples = split_samples(row.get("control_samples", ""))
    count_table = Path(row.get("count_table", ""))
    control_sgrna = row.get("control_sgrna", "")

    if method != "test":
        raise SystemExit(
            f"Run MAGeCK Test supports only method=test, got {method} for {contrast_name}"
        )

    if not treatment_samples:
        raise SystemExit(f"No treatment samples for contrast: {contrast_name}")

    if not control_samples:
        raise SystemExit(f"No control samples for contrast: {contrast_name}")

    if not count_table.exists():
        raise SystemExit(f"MAGeCK count table does not exist: {count_table}")

    contrast_outdir = CONTRAST_DIR / safe_name
    contrast_outdir.mkdir(parents=True, exist_ok=True)

    output_prefix = contrast_outdir / safe_name

    mageck_args = [
        "mageck",
        "test",
        "-k",
        str(count_table),
        "-t",
        ",".join(treatment_samples),
        "-c",
        ",".join(control_samples),
        "-n",
        str(output_prefix),
        "--norm-method",
        normalization
    ]

    if control_sgrna:
        control_path = Path(control_sgrna)
        if not control_path.exists():
            raise SystemExit(
                f"Control sgRNA file does not exist for {contrast_name}: {control_sgrna}"
            )
        mageck_args.extend(["--control-sgrna", str(control_path)])

    cmd = [
        conda_path,
        "run",
        "-p",
        str(MAGECK_ENV)
    ] + mageck_args

    log_path = LOG_DIR / f"{safe_name}.mageck.log"

    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    gene_summary = Path(str(output_prefix) + ".gene_summary.txt")
    sgrna_summary = Path(str(output_prefix) + ".sgrna_summary.txt")
    count_summary = Path(str(output_prefix) + ".countsummary.txt")

    status = "ok"
    if result.returncode != 0:
        status = "failed"
        failed.append(contrast_name)
    elif not gene_summary.exists():
        status = "missing_gene_summary"
        failed.append(contrast_name)

    run_rows.append({
        "contrast_name": contrast_name,
        "safe_contrast_name": safe_name,
        "status": status,
        "returncode": result.returncode,
        "method": method,
        "normalization": normalization,
        "treatment_samples": ",".join(treatment_samples),
        "control_samples": ",".join(control_samples),
        "count_table": str(count_table),
        "output_prefix": str(output_prefix),
        "contrast_outdir": str(contrast_outdir),
        "gene_summary": str(gene_summary),
        "sgrna_summary": str(sgrna_summary),
        "count_summary": str(count_summary),
        "log": str(log_path)
    })

manifest_fields = [
    "contrast_name",
    "safe_contrast_name",
    "status",
    "returncode",
    "method",
    "normalization",
    "treatment_samples",
    "control_samples",
    "count_table",
    "output_prefix",
    "contrast_outdir",
    "gene_summary",
    "sgrna_summary",
    "count_summary",
    "log"
]

with (OUTDIR / "mageck_run_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=manifest_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(run_rows)

summary = {
    "runner": conda_path,
    "mageck_env": str(MAGECK_ENV),
    "mageck_version_stdout": version_check.stdout,
    "mageck_version_stderr": version_check.stderr,
    "input_manifest": str(MANIFEST_PATH),
    "contrast_count": len(run_rows),
    "failed_contrasts": failed,
    "outputs": {
        "mageck_run_manifest": str(OUTDIR / "mageck_run_manifest.tsv"),
        "contrasts_dir": str(CONTRAST_DIR),
        "logs_dir": str(LOG_DIR)
    }
}

with (OUTDIR / "mageck_run_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"MAGeCK test completed for {len(run_rows)} contrast(s).")
print(f"Failed contrasts: {len(failed)}")
print(f"Outputs written to: {OUTDIR}")

if failed:
    raise SystemExit(
        "MAGeCK test failed for contrasts: "
        + ", ".join(failed)
        + ". Check logs in run_mageck_test/logs"
    )