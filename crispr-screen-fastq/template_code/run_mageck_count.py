#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("run_mageck_count")
LOGDIR = OUTDIR / "logs"
OUTDIR.mkdir(parents=True, exist_ok=True)
LOGDIR.mkdir(parents=True, exist_ok=True)

# Internal execution detail, not a user-facing workflow input.
MAGECK_ENV = Path("/home/francesco/.rolv/envs/mageck_py312")


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def parse_int(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return int(value)


def parse_fastq_list(value):
    value = clean_text(value)
    if not value:
        return []

    parts = []
    for chunk in value.replace(";", ",").split(","):
        chunk = chunk.strip()
        if chunk:
            parts.append(chunk)
    return parts


def read_tsv(path, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = [
            dict(row)
            for row in reader
            if any(clean_text(value) for value in row.values())
        ]

    if required and not fieldnames:
        raise SystemExit(f"Table has no header: {path}")

    if required and not rows:
        raise SystemExit(f"Table has no data rows: {path}")

    return fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def find_conda():
    candidates = [
        Path("/home/francesco/miniforge3/bin/conda"),
        Path("/home/francesco/miniforge3/condabin/conda"),
    ]

    for candidate in candidates:
        if candidate.exists():
            return str(candidate)

    found = shutil.which("conda")
    if found:
        return found

    return None


def mageck_command_prefix():
    conda_path = find_conda()

    if MAGECK_ENV.exists() and conda_path:
        return [conda_path, "run", "-p", str(MAGECK_ENV), "mageck"]

    mageck_path = shutil.which("mageck")
    if mageck_path:
        return [mageck_path]

    raise SystemExit(
        "MAGeCK executable not found. Expected either a working mageck on PATH "
        f"or MAGeCK installed in {MAGECK_ENV}."
    )


def normalize_mageck_count_table(input_path, output_path, sample_order):
    if not input_path.exists():
        raise SystemExit(f"MAGeCK count output not found: {input_path}")

    with input_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []

        if len(fieldnames) < 3:
            raise SystemExit(f"MAGeCK count table has too few columns: {input_path}")

        guide_col = fieldnames[0]
        gene_col = fieldnames[1]

        missing_samples = [
            sample
            for sample in sample_order
            if sample not in fieldnames
        ]

        if missing_samples:
            raise SystemExit(
                "MAGeCK count table is missing expected samples: "
                + ", ".join(missing_samples)
            )

        output_rows = []
        duplicate_guides = set()
        seen_guides = set()

        for row_number, row in enumerate(reader, start=2):
            guide = clean_text(row.get(guide_col))
            gene = clean_text(row.get(gene_col))

            if not guide:
                raise SystemExit(f"Missing sgRNA ID in MAGeCK count row {row_number}")

            if guide in seen_guides:
                duplicate_guides.add(guide)

            seen_guides.add(guide)

            out_row = {
                "sgRNA": guide,
                "Gene": gene
            }

            for sample in sample_order:
                raw_value = clean_text(row.get(sample))

                try:
                    count = int(float(raw_value))
                except Exception:
                    raise SystemExit(
                        f"Invalid count for sgRNA {guide}, sample {sample}: {raw_value}"
                    )

                if count < 0:
                    raise SystemExit(
                        f"Negative count for sgRNA {guide}, sample {sample}: {count}"
                    )

                out_row[sample] = count

            output_rows.append(out_row)

    if duplicate_guides:
        raise SystemExit(
            "Duplicate sgRNA IDs in MAGeCK count table: "
            + ", ".join(sorted(duplicate_guides)[:30])
        )

    if not output_rows:
        raise SystemExit("MAGeCK count table contains no sgRNAs")

    with output_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sgRNA", "Gene"] + sample_order,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(output_rows)

    return output_rows


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

normalization = clean_text(get_input_value(inputs, "NORMALIZATION", "median")).lower()
trim_5 = parse_int(get_input_value(inputs, "TRIM_5", 0), 0)
sgrna_length = parse_int(get_input_value(inputs, "SGRNA_LENGTH", 20), 20)

if normalization not in {"none", "median", "total", "control"}:
    raise SystemExit("NORMALIZATION must be one of: none, median, total, control")

if trim_5 < 0:
    raise SystemExit("TRIM_5 must be non-negative")

if sgrna_length <= 0:
    raise SystemExit("SGRNA_LENGTH must be positive")

fastq_manifest_path = Path("validate_crispr_fastq_inputs/fastq_manifest.tsv")
coldata_path = Path("prepare_sample_design/coldata.tsv")
library_path = Path("prepare_mageck_count_library/mageck_count_library.tsv")
negative_controls_path = Path("prepare_mageck_count_library/negative_control_sgrnas.txt")
inspect_summary_path = Path("inspect_crispr_fastq_reads/fastq_qc_summary.json")

if not fastq_manifest_path.exists():
    raise SystemExit(f"FASTQ manifest not found: {fastq_manifest_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample design not found: {coldata_path}")

if not library_path.exists():
    raise SystemExit(f"MAGeCK count library not found: {library_path}")

coldata_fields, coldata_rows = read_tsv(coldata_path, required=True)

if "sample" not in coldata_fields:
    raise SystemExit("prepare_sample_design/coldata.tsv must contain a 'sample' column")

sample_order = [
    clean_text(row.get("sample"))
    for row in coldata_rows
    if clean_text(row.get("sample"))
]

if not sample_order:
    raise SystemExit("No samples found in prepared sample design.")

fastq_fields, fastq_rows = read_tsv(fastq_manifest_path, required=True)

if "sample" not in fastq_fields or "fastq" not in fastq_fields:
    raise SystemExit("FASTQ manifest must contain 'sample' and 'fastq' columns")

fastqs_by_sample = {}

for row in fastq_rows:
    sample = clean_text(row.get("sample"))
    fastqs = parse_fastq_list(row.get("fastq"))

    if not sample:
        continue

    if not fastqs:
        raise SystemExit(f"No FASTQ file listed for sample {sample}")

    resolved_fastqs = []
    for fastq in fastqs:
        fastq_path = Path(fastq)

        if not fastq_path.exists():
            raise SystemExit(f"FASTQ file does not exist for sample {sample}: {fastq_path}")

        resolved_fastqs.append(str(fastq_path))

    fastqs_by_sample[sample] = resolved_fastqs

missing_fastq_samples = [
    sample
    for sample in sample_order
    if sample not in fastqs_by_sample
]

if missing_fastq_samples:
    raise SystemExit(
        "Samples in prepared sample design missing from FASTQ manifest: "
        + ", ".join(missing_fastq_samples)
    )

extra_fastq_samples = sorted(set(fastqs_by_sample) - set(sample_order))
if extra_fastq_samples:
    raise SystemExit(
        "FASTQ manifest has samples not present in prepared sample design: "
        + ", ".join(extra_fastq_samples)
    )

# MAGeCK accepts comma-separated technical replicates for one sample.
fastq_arguments = [
    ",".join(fastqs_by_sample[sample])
    for sample in sample_order
]

prefix = OUTDIR / "mageck_count"
mageck_prefix = mageck_command_prefix()

cmd = mageck_prefix + [
    "count",
    "-l", str(library_path),
    "--fastq"
] + fastq_arguments + [
    "--sample-label", ",".join(sample_order),
    "--norm-method", normalization,
    "--trim-5", str(trim_5),
    "--sgrna-len", str(sgrna_length),
    "-n", str(prefix)
]

if normalization == "control" and negative_controls_path.exists():
    cmd.extend(["--control-sgrna", str(negative_controls_path)])

command_manifest = {
    "command": cmd,
    "sample_order": sample_order,
    "normalization": normalization,
    "trim_5": trim_5,
    "sgrna_length": sgrna_length,
    "mageck_env": str(MAGECK_ENV) if MAGECK_ENV.exists() else None,
    "used_upstream_fastq_qc": inspect_summary_path.exists()
}

with (OUTDIR / "mageck_count_command.json").open("w", encoding="utf-8") as fh:
    json.dump(command_manifest, fh, indent=2)

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True
)

log_path = LOGDIR / "mageck_count.log"
with log_path.open("w", encoding="utf-8") as log:
    log.write("COMMAND:\n")
    log.write(" ".join(cmd))
    log.write("\n\nSTDOUT:\n")
    log.write(result.stdout)
    log.write("\n\nSTDERR:\n")
    log.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(f"MAGeCK count failed. See log: {log_path}")

mageck_count_table = Path(str(prefix) + ".count.txt")

if not mageck_count_table.exists():
    candidates = sorted(OUTDIR.glob("*.count.txt"))
    if candidates:
        mageck_count_table = candidates[0]
    else:
        raise SystemExit(
            "MAGeCK count finished but no .count.txt output was found in "
            f"{OUTDIR}"
        )

standard_count_table = OUTDIR / "sgRNA_counts.tsv"
count_rows = normalize_mageck_count_table(
    mageck_count_table,
    standard_count_table,
    sample_order
)

sample_depth_rows = []
for sample in sample_order:
    total = sum(int(row[sample]) for row in count_rows)
    nonzero = sum(1 for row in count_rows if int(row[sample]) > 0)
    sample_depth_rows.append({
        "sample": sample,
        "total_counted_reads": total,
        "nonzero_sgrnas": nonzero,
        "sgrna_count": len(count_rows),
        "nonzero_sgrna_percent": round(nonzero / len(count_rows) * 100.0, 4)
    })

write_tsv(
    OUTDIR / "sample_count_depth.tsv",
    sample_depth_rows,
    [
        "sample",
        "total_counted_reads",
        "nonzero_sgrnas",
        "sgrna_count",
        "nonzero_sgrna_percent"
    ]
)

output_files = sorted(
    str(path)
    for path in OUTDIR.iterdir()
    if path.is_file()
)

mageck_countsummary = Path(str(prefix) + ".countsummary.txt")
summary = {
    "sample_count": len(sample_order),
    "sgrna_count": len(count_rows),
    "sample_order": sample_order,
    "normalization": normalization,
    "trim_5": trim_5,
    "sgrna_length": sgrna_length,
    "mageck_count_table": str(mageck_count_table),
    "standard_count_table": str(standard_count_table),
    "mageck_countsummary": str(mageck_countsummary),
    "mageck_countsummary_exists": mageck_countsummary.exists(),
    "log": str(log_path),
    "output_files": output_files,
    "outputs": {
        "sgRNA_counts": str(standard_count_table),
        "sample_count_depth": str(OUTDIR / "sample_count_depth.tsv"),
        "mageck_count_command": str(OUTDIR / "mageck_count_command.json"),
        "mageck_count_log": str(log_path)
    }
}

with (OUTDIR / "mageck_count_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with (OUTDIR / "count_table_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["SGRNA_COUNT_TABLE", str(standard_count_table)])
    writer.writerow(["MAGECK_COUNT_TABLE", str(mageck_count_table)])
    writer.writerow(["SAMPLE_COUNT_DEPTH", str(OUTDIR / "sample_count_depth.tsv")])

print("MAGeCK count completed.")
print(f"Samples: {len(sample_order)}")
print(f"sgRNAs: {len(count_rows)}")
print(f"Count table written to: {standard_count_table}")
print(f"Outputs written to: {OUTDIR}")