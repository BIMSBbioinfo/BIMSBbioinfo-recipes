#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prepare_mageck_input")
OUTDIR.mkdir(parents=True, exist_ok=True)

CONTRAST_DIR = OUTDIR / "contrasts"
CONTRAST_DIR.mkdir(parents=True, exist_ok=True)


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def guess_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def read_table(path):
    if not path.exists():
        raise SystemExit(f"Table does not exist: {path}")

    delimiter = guess_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: clean_text(value) for key, value in row.items()}
            for row in reader
            if any(clean_text(value) for value in row.values())
        ]

    return list(reader.fieldnames), rows


def first_existing_field(fields, candidates):
    lower_map = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate in fields:
            return candidate
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def split_sample_list(value):
    value = clean_text(value).replace(";", ",")
    return [item.strip() for item in value.split(",") if item.strip()]


def clean_label(value):
    cleaned = []
    for char in clean_text(value):
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")

    result = "".join(cleaned).strip("_")
    return result or "contrast"


def to_int_count(value, guide, sample):
    try:
        numeric = float(value)
    except ValueError:
        raise SystemExit(f"Non-numeric count for {guide}, sample {sample}: {value}")

    if numeric < 0:
        raise SystemExit(f"Negative count for {guide}, sample {sample}: {value}")

    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise SystemExit(f"Non-integer count for {guide}, sample {sample}: {value}")

    return rounded


inputs = read_input_json()

count_table_path = Path("standardize_sgrna_count_matrix/sgRNA_counts.tsv")
negative_controls_path = Path("prepare_mageck_count_library/negative_control_sgrnas.txt")

if not count_table_path.exists():
    count_table_path = Path(
        get_input_value(inputs, "COUNT_TABLE", "input/counts/sgRNA_counts.tsv")
    )

if not negative_controls_path.exists():
    negative_controls_path = Path(
        get_input_value(inputs, "NEGATIVE_CONTROLS", "input/library/negative_control_sgrnas.txt")
    )

default_method = clean_text(get_input_value(inputs, "MAGeCK_METHOD", "test")) or "test"
normalization = clean_text(get_input_value(inputs, "NORMALIZATION", "median")) or "median"

coldata_path = Path("prepare_sample_design/coldata.tsv")
contrast_design_path = Path("prepare_sample_design/contrast_design.tsv")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample design not found: {coldata_path}")

if not contrast_design_path.exists():
    raise SystemExit(f"Prepared contrast design not found: {contrast_design_path}")

if not count_table_path.exists():
    raise SystemExit(f"Count table does not exist: {count_table_path}")

count_fields, count_rows = read_table(count_table_path)
coldata_fields, coldata_rows = read_table(coldata_path)
contrast_fields, contrast_rows = read_table(contrast_design_path)

if not count_rows:
    raise SystemExit("Count table contains no sgRNA rows.")

if not coldata_rows:
    raise SystemExit("Prepared sample design contains no sample rows.")

if not contrast_rows:
    raise SystemExit("Prepared contrast design contains no contrast rows.")

guide_col = first_existing_field(count_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
gene_col = first_existing_field(count_fields, ["Gene", "gene", "gene_id", "target_gene"])

if guide_col is None:
    raise SystemExit("Count table must contain an sgRNA column.")

if gene_col is None:
    raise SystemExit("Count table must contain a Gene column.")

if "sample" not in coldata_fields:
    raise SystemExit("prepare_sample_design/coldata.tsv must contain a sample column.")

sample_order = []
seen_samples = set()

for row in coldata_rows:
    sample = clean_text(row.get("sample"))
    if not sample:
        continue

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample in prepared sample design: {sample}")

    sample_order.append(sample)
    seen_samples.add(sample)

if not sample_order:
    raise SystemExit("No samples found in prepared sample design.")

missing_count_samples = [sample for sample in sample_order if sample not in count_fields]
if missing_count_samples:
    raise SystemExit(
        "Samples from prepared sample design missing in count table: "
        + ", ".join(missing_count_samples)
    )

required_contrast_cols = {"contrast_name", "treatment_samples", "control_samples"}
missing_contrast_cols = required_contrast_cols - set(contrast_fields)

if missing_contrast_cols:
    raise SystemExit(
        "Prepared contrast design missing columns: "
        + ", ".join(sorted(missing_contrast_cols))
    )

seen_guides = set()
mageck_rows = []

for row_number, row in enumerate(count_rows, start=2):
    guide = clean_text(row.get(guide_col))
    gene = clean_text(row.get(gene_col))

    if not guide:
        raise SystemExit(f"Missing sgRNA ID at count table row {row_number}")

    if guide in seen_guides:
        raise SystemExit(f"Duplicate sgRNA ID in count table: {guide}")

    if not gene:
        gene = "NA"

    values = []
    for sample in sample_order:
        values.append(to_int_count(row.get(sample, ""), guide, sample))

    mageck_rows.append({
        "sgRNA": guide,
        "Gene": gene,
        "counts": values
    })

    seen_guides.add(guide)

if not mageck_rows:
    raise SystemExit("No sgRNA rows available for MAGeCK input.")

mageck_count_table = OUTDIR / "mageck_count_table.tsv"

with mageck_count_table.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["sgRNA", "Gene"] + sample_order)

    for row in mageck_rows:
        writer.writerow([row["sgRNA"], row["Gene"]] + row["counts"])

control_sgrna_output = ""
if negative_controls_path.exists():
    control_sgrna_output = str(OUTDIR / "negative_control_sgrnas.txt")

    with negative_controls_path.open("r", encoding="utf-8-sig") as source:
        controls = [
            line.strip()
            for line in source
            if line.strip() and not line.strip().startswith("#")
        ]

    present_guides = {row["sgRNA"] for row in mageck_rows}
    missing_controls = sorted(
        guide for guide in controls
        if guide not in present_guides
    )

    if missing_controls:
        raise SystemExit(
            "Negative-control sgRNAs not found in count table: "
            + ", ".join(missing_controls[:20])
        )

    with (OUTDIR / "negative_control_sgrnas.txt").open("w", encoding="utf-8") as fh:
        for guide in controls:
            fh.write(guide + "\n")

command_rows = []
contrast_manifest_rows = []

for row in contrast_rows:
    contrast_name = clean_text(row.get("contrast_name"))
    if not contrast_name:
        raise SystemExit("Prepared contrast design contains a row without contrast_name.")

    treatment_samples = split_sample_list(row.get("treatment_samples"))
    control_samples = split_sample_list(row.get("control_samples"))

    if not treatment_samples:
        raise SystemExit(f"Contrast {contrast_name} has no treatment samples.")

    if not control_samples:
        raise SystemExit(f"Contrast {contrast_name} has no control samples.")

    missing_samples = [
        sample for sample in treatment_samples + control_samples
        if sample not in sample_order
    ]
    if missing_samples:
        raise SystemExit(
            f"Contrast {contrast_name} uses samples absent from prepared sample design: "
            + ", ".join(missing_samples)
        )

    overlap = sorted(set(treatment_samples) & set(control_samples))
    if overlap:
        raise SystemExit(
            f"Contrast {contrast_name} has samples in both treatment and control: "
            + ", ".join(overlap)
        )

    method = clean_text(row.get("mageck_method")) or default_method
    norm_method = clean_text(row.get("normalization")) or normalization

    if method != "test":
        raise SystemExit(
            f"Prepare MAGeCK Input currently supports MAGeCK_METHOD=test, got: {method}"
        )

    safe_name = clean_label(contrast_name)
    contrast_outdir = CONTRAST_DIR / safe_name
    contrast_outdir.mkdir(parents=True, exist_ok=True)

    prefix = contrast_outdir / safe_name

    config_path = contrast_outdir / "mageck_contrast_config.tsv"
    with config_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["field", "value"])
        writer.writerow(["contrast_name", contrast_name])
        writer.writerow(["safe_contrast_name", safe_name])
        writer.writerow(["treatment_samples", ",".join(treatment_samples)])
        writer.writerow(["control_samples", ",".join(control_samples)])
        writer.writerow(["treatment_label", clean_text(row.get("treatment_label")) or "treatment"])
        writer.writerow(["control_label", clean_text(row.get("control_label")) or "control"])
        writer.writerow(["mageck_method", method])
        writer.writerow(["normalization", norm_method])
        writer.writerow(["count_table", str(mageck_count_table)])
        writer.writerow(["output_prefix", str(prefix)])
        writer.writerow(["control_sgrna", control_sgrna_output])

    cmd = [
        "mageck",
        "test",
        "-k",
        str(mageck_count_table),
        "-t",
        ",".join(treatment_samples),
        "-c",
        ",".join(control_samples),
        "-n",
        str(prefix),
        "--norm-method",
        norm_method
    ]

    if control_sgrna_output:
        cmd.extend(["--control-sgrna", control_sgrna_output])

    command_rows.append({
        "contrast_name": contrast_name,
        "safe_contrast_name": safe_name,
        "method": method,
        "normalization": norm_method,
        "treatment_samples": ",".join(treatment_samples),
        "control_samples": ",".join(control_samples),
        "count_table": str(mageck_count_table),
        "output_prefix": str(prefix),
        "contrast_outdir": str(contrast_outdir),
        "control_sgrna": control_sgrna_output,
        "command": " ".join(cmd)
    })

    contrast_manifest_rows.append({
        "contrast_name": contrast_name,
        "safe_contrast_name": safe_name,
        "contrast_config": str(config_path),
        "contrast_outdir": str(contrast_outdir),
        "output_prefix": str(prefix)
    })

command_fields = [
    "contrast_name",
    "safe_contrast_name",
    "method",
    "normalization",
    "treatment_samples",
    "control_samples",
    "count_table",
    "output_prefix",
    "contrast_outdir",
    "control_sgrna",
    "command"
]

with (OUTDIR / "mageck_command_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=command_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(command_rows)

contrast_manifest_fields = [
    "contrast_name",
    "safe_contrast_name",
    "contrast_config",
    "contrast_outdir",
    "output_prefix"
]

with (OUTDIR / "contrast_input_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=contrast_manifest_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(contrast_manifest_rows)

summary = {
    "input_count_table": str(count_table_path),
    "prepared_count_table": str(mageck_count_table),
    "sample_count": len(sample_order),
    "sgrna_count": len(mageck_rows),
    "contrast_count": len(command_rows),
    "normalization": normalization,
    "default_method": default_method,
    "negative_control_sgrna_file": control_sgrna_output,
    "outputs": {
        "mageck_count_table": str(mageck_count_table),
        "mageck_command_manifest": str(OUTDIR / "mageck_command_manifest.tsv"),
        "contrast_input_manifest": str(OUTDIR / "contrast_input_manifest.tsv"),
        "contrast_dir": str(CONTRAST_DIR)
    }
}

with (OUTDIR / "mageck_input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Prepared MAGeCK count table: {mageck_count_table}")
print(f"Samples: {len(sample_order)}")
print(f"sgRNAs: {len(mageck_rows)}")
print(f"Contrasts: {len(command_rows)}")
print(f"Outputs written to: {OUTDIR}")