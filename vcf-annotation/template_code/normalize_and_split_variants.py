#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("normalize_and_split_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATE_MANIFEST = Path("validate_vcf_inputs/input_manifest.json")
RESOURCE_MANIFEST = Path("check_annotation_resources/annotation_resource_manifest.json")


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_json(path):
    if not Path(path).exists():
        return {}
    with Path(path).open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def load_fasta(path):
    sequences = {}
    current = None
    chunks = []

    with open_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current is not None:
                    sequences[current] = "".join(chunks).upper()

                current = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)

    if current is not None:
        sequences[current] = "".join(chunks).upper()

    return sequences


def parse_vcf_meta_number(header_lines, prefix):
    number_by_id = {}

    for line in header_lines:
        if not line.startswith(prefix):
            continue

        id_match = re.search(r"ID=([^,>]+)", line)
        number_match = re.search(r"Number=([^,>]+)", line)

        if id_match and number_match:
            number_by_id[id_match.group(1)] = number_match.group(1)

    return number_by_id


def split_info_field(info_text, info_number_by_id, alt_index):
    if info_text in {"", "."}:
        fields = []
    else:
        fields = info_text.split(";")

    output = []

    for token in fields:
        if not token:
            continue

        if "=" not in token:
            output.append(token)
            continue

        key, value = token.split("=", 1)
        number = info_number_by_id.get(key)

        if number == "A":
            values = value.split(",")
            if len(values) >= alt_index:
                value = values[alt_index - 1]
        elif number == "R":
            values = value.split(",")
            if len(values) > alt_index:
                value = ",".join([values[0], values[alt_index]])

        output.append(f"{key}={value}")

    return output


def format_info_field(tokens, extra_fields):
    all_tokens = list(tokens)

    for key, value in extra_fields.items():
        value = str(value).replace(" ", "_").replace(";", ",")
        all_tokens.append(f"{key}={value}")

    if not all_tokens:
        return "."

    return ";".join(all_tokens)


def split_gt(gt, alt_index):
    if gt in {"", "."}:
        return gt

    sep = "|" if "|" in gt else "/"
    alleles = gt.split(sep)
    mapped = []

    for allele in alleles:
        if allele == ".":
            mapped.append(".")
            continue

        try:
            allele_i = int(allele)
        except ValueError:
            mapped.append(".")
            continue

        if allele_i == 0:
            mapped.append("0")
        elif allele_i == alt_index:
            mapped.append("1")
        else:
            mapped.append(".")

    return sep.join(mapped)


def split_sample_value(format_keys, sample_value, format_number_by_id, alt_index):
    if sample_value in {"", "."}:
        return sample_value

    values = sample_value.split(":")
    if len(values) < len(format_keys):
        values = values + ["."] * (len(format_keys) - len(values))

    output = []

    for key, value in zip(format_keys, values):
        number = format_number_by_id.get(key)

        if key == "GT":
            output.append(split_gt(value, alt_index))
        elif key == "AD":
            parts = value.split(",")
            if len(parts) > alt_index:
                output.append(",".join([parts[0], parts[alt_index]]))
            else:
                output.append(value)
        elif number == "A":
            parts = value.split(",")
            if len(parts) >= alt_index:
                output.append(parts[alt_index - 1])
            else:
                output.append(value)
        elif number == "R":
            parts = value.split(",")
            if len(parts) > alt_index:
                output.append(",".join([parts[0], parts[alt_index]]))
            else:
                output.append(value)
        else:
            output.append(value)

    return ":".join(output)


def classify_variant(ref, alt):
    if alt.startswith("<") and alt.endswith(">"):
        return "symbolic"
    if alt == "*":
        return "spanning_deletion"
    if len(ref) == 1 and len(alt) == 1:
        return "snp" if ref != alt else "no_change"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    if len(ref) == len(alt):
        return "mnp"
    return "complex"


def normalize_ref_alt(pos, ref, alt):
    original = (pos, ref, alt)
    notes = []

    if alt.startswith("<") and alt.endswith(">"):
        return pos, ref, alt, "symbolic_not_trimmed"

    if alt in {"*", "."}:
        return pos, ref, alt, "special_alt_not_trimmed"

    ref = ref.upper()
    alt = alt.upper()

    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
        notes.append("trimmed_common_suffix")

    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos += 1
        ref = ref[1:]
        alt = alt[1:]
        notes.append("trimmed_common_prefix")

    if (pos, ref, alt) == original:
        notes.append("unchanged")

    return pos, ref, alt, ",".join(notes)


def get_reference_slice(reference_sequences, chrom, pos_1based, length):
    seq = reference_sequences.get(chrom)
    if seq is None:
        return None

    start = pos_1based - 1
    end = start + length

    if start < 0 or end > len(seq):
        return None

    return seq[start:end].upper()


def genotype_summary(format_text, sample_values):
    counts = {
        "hom_ref": 0,
        "het": 0,
        "hom_alt": 0,
        "missing": 0,
        "samples_with_alt": 0
    }

    if not format_text or not sample_values:
        return counts

    format_keys = format_text.split(":")
    if "GT" not in format_keys:
        counts["missing"] = len(sample_values)
        return counts

    gt_index = format_keys.index("GT")

    for sample_value in sample_values:
        parts = sample_value.split(":")
        if len(parts) <= gt_index:
            counts["missing"] += 1
            continue

        gt = parts[gt_index]
        sep = "|" if "|" in gt else "/"
        alleles = gt.split(sep)

        if not alleles or any(allele == "." for allele in alleles):
            counts["missing"] += 1
        elif all(allele == "0" for allele in alleles):
            counts["hom_ref"] += 1
        elif all(allele == "1" for allele in alleles):
            counts["hom_alt"] += 1
            counts["samples_with_alt"] += 1
        elif "1" in alleles:
            counts["het"] += 1
            counts["samples_with_alt"] += 1
        else:
            counts["missing"] += 1

    return counts


def parse_info_value(info_text, key):
    if info_text in {"", "."}:
        return ""

    pattern = re.compile(r"(?:^|;)" + re.escape(key) + r"=([^;]+)")
    match = pattern.search(info_text)

    if not match:
        return ""

    return match.group(1)


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

inputs = read_json(INPUT_JSON)
validate_manifest = read_json(VALIDATE_MANIFEST)
resource_manifest = read_json(RESOURCE_MANIFEST)

if validate_manifest.get("status") == "ERROR":
    raise SystemExit("Validate VCF Inputs reported ERROR. Fix that node before normalization.")

if resource_manifest.get("status") == "ERROR":
    raise SystemExit("Check Annotation Resources reported ERROR. Fix that node before normalization.")

vcf_file = Path(
    validate_manifest.get("inputs", {}).get(
        "vcf_file",
        get_input_value(inputs, "VCF_FILE", "input/variants/cohort_variants.vcf")
    )
)

genome_fasta = Path(
    resource_manifest.get("inputs", {}).get(
        "genome_fasta",
        validate_manifest.get("inputs", {}).get(
            "genome_fasta",
            get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa")
        )
    )
)

genome_assembly = str(
    validate_manifest.get(
        "genome_assembly",
        get_input_value(inputs, "GENOME_ASSEMBLY", "custom_reference")
    )
)

if not vcf_file.exists():
    raise SystemExit(f"VCF file does not exist: {vcf_file}")

if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

reference_sequences = load_fasta(genome_fasta)

header_lines = []
column_header = None
records = []

with open_text(vcf_file) as fh:
    for line_number, raw in enumerate(fh, start=1):
        line = raw.rstrip("\n\r")
        if not line:
            continue

        if line.startswith("##"):
            header_lines.append(line)
            continue

        if line.startswith("#CHROM"):
            column_header = line.split("\t")
            continue

        if column_header is None:
            raise SystemExit(f"VCF record encountered before #CHROM header at line {line_number}")

        parts = line.split("\t")
        if len(parts) < 8:
            raise SystemExit(f"VCF record at line {line_number} has fewer than 8 columns")

        records.append({
            "line_number": line_number,
            "parts": parts
        })

if column_header is None:
    raise SystemExit("VCF #CHROM header was not found")

info_number_by_id = parse_vcf_meta_number(header_lines, "##INFO=<")
format_number_by_id = parse_vcf_meta_number(header_lines, "##FORMAT=<")

samples = column_header[9:] if len(column_header) > 9 else []

split_vcf_path = OUTDIR / "normalized_split_variants.vcf"
split_tsv_path = OUTDIR / "normalized_split_variants.tsv"
mapping_path = OUTDIR / "variant_normalization_mapping.tsv"
issues_path = OUTDIR / "normalization_issues.csv"

output_header = list(header_lines)

extra_info_headers = [
    '##INFO=<ID=ORIGINAL_CHROM,Number=1,Type=String,Description="Original chromosome before split/normalization">',
    '##INFO=<ID=ORIGINAL_POS,Number=1,Type=Integer,Description="Original 1-based position before split/normalization">',
    '##INFO=<ID=ORIGINAL_REF,Number=1,Type=String,Description="Original REF allele before split/normalization">',
    '##INFO=<ID=ORIGINAL_ALT,Number=1,Type=String,Description="Original ALT allele before split/normalization">',
    '##INFO=<ID=ORIGINAL_ALT_INDEX,Number=1,Type=Integer,Description="Original ALT allele index after multiallelic splitting">',
    '##INFO=<ID=VARIANT_CLASS,Number=1,Type=String,Description="Variant class after split/normalization">',
    '##INFO=<ID=NORMALIZATION_NOTE,Number=1,Type=String,Description="Normalization operation summary">',
    '##INFO=<ID=REF_FASTA_MATCH,Number=1,Type=String,Description="Whether normalized REF matches the reference FASTA">'
]

existing_info_ids = set()
for line in output_header:
    match = re.search(r"##INFO=<ID=([^,>]+)", line)
    if match:
        existing_info_ids.add(match.group(1))

for line in extra_info_headers:
    match = re.search(r"##INFO=<ID=([^,>]+)", line)
    if match and match.group(1) not in existing_info_ids:
        output_header.append(line)

output_header.append("##ROLV_NORMALIZATION=split_multiallelic_and_minimal_allele_trimming")
output_header.append("\t".join(column_header))

split_records = []
mapping_rows = []
issue_rows = []

variant_type_counts = {}
filter_counts = {}
ref_match_counts = {"yes": 0, "no": 0, "not_checked": 0}

with split_vcf_path.open("w", encoding="utf-8", newline="") as out_vcf:
    for line in output_header:
        out_vcf.write(line + "\n")

    for record in records:
        parts = record["parts"]

        chrom = parts[0]
        pos = int(parts[1])
        variant_id = parts[2]
        ref = parts[3].upper()
        alt_text = parts[4].upper()
        qual = parts[5]
        filt = parts[6]
        info_text = parts[7]
        format_text = parts[8] if len(parts) > 8 else ""
        sample_values = parts[9:] if len(parts) > 9 else []

        alt_alleles = alt_text.split(",")
        original_alt_count = len(alt_alleles)

        for alt_index, alt in enumerate(alt_alleles, start=1):
            normalized_pos, normalized_ref, normalized_alt, normalization_note = normalize_ref_alt(
                pos,
                ref,
                alt
            )

            variant_class = classify_variant(normalized_ref, normalized_alt)

            reference_ref = get_reference_slice(
                reference_sequences,
                chrom,
                normalized_pos,
                len(normalized_ref)
            )

            if reference_ref is None:
                ref_match = "not_checked"
            elif reference_ref == normalized_ref.upper():
                ref_match = "yes"
            else:
                ref_match = "no"
                issue_rows.append({
                    "severity": "WARNING",
                    "variant_id": variant_id,
                    "chrom": chrom,
                    "pos": normalized_pos,
                    "issue": (
                        f"Normalized REF {normalized_ref} does not match FASTA sequence "
                        f"{reference_ref} at {chrom}:{normalized_pos}"
                    )
                })

            ref_match_counts[ref_match] = ref_match_counts.get(ref_match, 0) + 1
            variant_type_counts[variant_class] = variant_type_counts.get(variant_class, 0) + 1
            filter_counts[filt] = filter_counts.get(filt, 0) + 1

            if original_alt_count == 1:
                normalized_id = (
                    variant_id
                    if variant_id not in {"", "."}
                    else f"{chrom}_{normalized_pos}_{normalized_ref}_{normalized_alt}"
                )
            else:
                base_id = (
                    variant_id
                    if variant_id not in {"", "."}
                    else f"{chrom}_{pos}_{ref}_{alt_text}"
                )
                normalized_id = f"{base_id}_ALT{alt_index}"

            split_info_tokens = split_info_field(info_text, info_number_by_id, alt_index)
            split_info = format_info_field(
                split_info_tokens,
                {
                    "ORIGINAL_CHROM": chrom,
                    "ORIGINAL_POS": pos,
                    "ORIGINAL_REF": ref,
                    "ORIGINAL_ALT": alt,
                    "ORIGINAL_ALT_INDEX": alt_index,
                    "VARIANT_CLASS": variant_class,
                    "NORMALIZATION_NOTE": normalization_note,
                    "REF_FASTA_MATCH": ref_match
                }
            )

            format_keys = format_text.split(":") if format_text else []
            split_sample_values = [
                split_sample_value(format_keys, sample_value, format_number_by_id, alt_index)
                for sample_value in sample_values
            ]

            out_parts = [
                chrom,
                str(normalized_pos),
                normalized_id,
                normalized_ref,
                normalized_alt,
                qual,
                filt,
                split_info
            ]

            if format_text:
                out_parts.append(format_text)
                out_parts.extend(split_sample_values)

            out_vcf.write("\t".join(out_parts) + "\n")

            gt_counts = genotype_summary(format_text, split_sample_values)

            split_records.append({
                "normalized_variant_id": normalized_id,
                "chrom": chrom,
                "pos": normalized_pos,
                "ref": normalized_ref,
                "alt": normalized_alt,
                "variant_class": variant_class,
                "qual": qual,
                "filter": filt,
                "info_dp": parse_info_value(split_info, "DP"),
                "info_mq": parse_info_value(split_info, "MQ"),
                "ref_fasta_match": ref_match,
                "sample_count": len(samples),
                "hom_ref_count": gt_counts["hom_ref"],
                "het_count": gt_counts["het"],
                "hom_alt_count": gt_counts["hom_alt"],
                "missing_gt_count": gt_counts["missing"],
                "samples_with_alt_count": gt_counts["samples_with_alt"],
                "original_variant_id": variant_id,
                "original_chrom": chrom,
                "original_pos": pos,
                "original_ref": ref,
                "original_alt": alt,
                "original_alt_index": alt_index,
                "original_alt_count": original_alt_count,
                "source_line": record["line_number"],
                "normalization_note": normalization_note
            })

            mapping_rows.append({
                "source_line": record["line_number"],
                "original_variant_id": variant_id,
                "original_chrom": chrom,
                "original_pos": pos,
                "original_ref": ref,
                "original_alt_field": alt_text,
                "original_alt": alt,
                "original_alt_index": alt_index,
                "original_alt_count": original_alt_count,
                "normalized_variant_id": normalized_id,
                "normalized_chrom": chrom,
                "normalized_pos": normalized_pos,
                "normalized_ref": normalized_ref,
                "normalized_alt": normalized_alt,
                "variant_class": variant_class,
                "normalization_note": normalization_note,
                "ref_fasta_match": ref_match
            })

split_fieldnames = [
    "normalized_variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_class",
    "qual",
    "filter",
    "info_dp",
    "info_mq",
    "ref_fasta_match",
    "sample_count",
    "hom_ref_count",
    "het_count",
    "hom_alt_count",
    "missing_gt_count",
    "samples_with_alt_count",
    "original_variant_id",
    "original_chrom",
    "original_pos",
    "original_ref",
    "original_alt",
    "original_alt_index",
    "original_alt_count",
    "source_line",
    "normalization_note"
]

write_tsv(split_tsv_path, split_records, split_fieldnames)

mapping_fieldnames = [
    "source_line",
    "original_variant_id",
    "original_chrom",
    "original_pos",
    "original_ref",
    "original_alt_field",
    "original_alt",
    "original_alt_index",
    "original_alt_count",
    "normalized_variant_id",
    "normalized_chrom",
    "normalized_pos",
    "normalized_ref",
    "normalized_alt",
    "variant_class",
    "normalization_note",
    "ref_fasta_match"
]

write_tsv(mapping_path, mapping_rows, mapping_fieldnames)

if issue_rows:
    write_csv(
        issues_path,
        issue_rows,
        ["severity", "variant_id", "chrom", "pos", "issue"]
    )
else:
    write_csv(
        issues_path,
        [{
            "severity": "PASS",
            "variant_id": "",
            "chrom": "",
            "pos": "",
            "issue": "No normalization issues found"
        }],
        ["severity", "variant_id", "chrom", "pos", "issue"]
    )

write_tsv(
    OUTDIR / "variant_type_summary.tsv",
    [
        {"variant_class": key, "count": value}
        for key, value in sorted(variant_type_counts.items())
    ],
    ["variant_class", "count"]
)

write_tsv(
    OUTDIR / "filter_summary.tsv",
    [
        {"filter": key, "count": value}
        for key, value in sorted(filter_counts.items())
    ],
    ["filter", "count"]
)

multiallelic_records_split = len({
    row["source_line"]
    for row in mapping_rows
    if int(row["original_alt_count"]) > 1
})

summary_rows = [
    {"metric": "genome_assembly", "value": genome_assembly},
    {"metric": "input_vcf", "value": str(vcf_file)},
    {"metric": "input_records", "value": len(records)},
    {"metric": "normalized_split_records", "value": len(split_records)},
    {"metric": "sample_count", "value": len(samples)},
    {"metric": "multiallelic_records_split", "value": multiallelic_records_split},
    {"metric": "ref_fasta_match_yes", "value": ref_match_counts.get("yes", 0)},
    {"metric": "ref_fasta_match_no", "value": ref_match_counts.get("no", 0)},
    {"metric": "ref_fasta_match_not_checked", "value": ref_match_counts.get("not_checked", 0)},
    {"metric": "normalization_issue_count", "value": len(issue_rows)}
]

write_tsv(
    OUTDIR / "normalization_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

status = "PASS"
if issue_rows:
    status = "WARNING"

manifest = {
    "status": status,
    "genome_assembly": genome_assembly,
    "inputs": {
        "vcf_file": str(vcf_file),
        "genome_fasta": str(genome_fasta),
        "validate_manifest": str(VALIDATE_MANIFEST) if VALIDATE_MANIFEST.exists() else None,
        "annotation_resource_manifest": str(RESOURCE_MANIFEST) if RESOURCE_MANIFEST.exists() else None
    },
    "counts": {
        "input_records": len(records),
        "normalized_split_records": len(split_records),
        "sample_count": len(samples),
        "multiallelic_records_split": multiallelic_records_split,
        "normalization_issue_count": len(issue_rows)
    },
    "outputs": {
        "normalized_split_vcf": str(split_vcf_path),
        "normalized_split_variants": str(split_tsv_path),
        "variant_normalization_mapping": str(mapping_path),
        "normalization_summary": str(OUTDIR / "normalization_summary.tsv"),
        "variant_type_summary": str(OUTDIR / "variant_type_summary.tsv"),
        "filter_summary": str(OUTDIR / "filter_summary.tsv"),
        "normalization_issues": str(issues_path)
    }
}

with (OUTDIR / "normalized_variant_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Variant normalization and splitting complete.")
print(f"Status: {status}")
print(f"Input VCF records: {len(records)}")
print(f"Normalized split records: {len(split_records)}")
print(f"Samples: {len(samples)}")
print(f"Multiallelic records split: {multiallelic_records_split}")
print(f"Outputs written to: {OUTDIR}")