#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("normalize_and_split_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

DEFAULT_VCF = "input/variants/germline_family_variants.vcf"
VALIDATED_PATHS = Path("validate_germline_vcf_inputs/validated_paths.tsv")
INPUT_JSON = Path("input.json")


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def resolve_vcf_path():
    path = DEFAULT_VCF

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        path = input_value(data, "VCF_FILE", path)

    if VALIDATED_PATHS.exists():
        with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                if (row.get("name") or "").strip() == "VCF_FILE":
                    candidate = (row.get("path") or "").strip()
                    if candidate:
                        path = candidate

    return Path(path)


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_info(text):
    info = {}
    if text in {"", "."}:
        return info
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        elif item:
            info[item] = "TRUE"
    return info


def format_info(info):
    if not info:
        return "."
    out = []
    for key, value in info.items():
        out.append(key if value == "TRUE" else f"{key}={value}")
    return ";".join(out)


def parse_gt(gt):
    if gt in {"", "."}:
        return [], "/"
    sep = "|" if "|" in gt else "/"
    return gt.replace("|", "/").split("/"), sep


def normalize_ref_alt(pos, ref, alt):
    pos = int(pos)
    ref = ref.upper()
    alt = alt.upper()

    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]

    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos += 1

    return pos, ref, alt


def variant_type(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnp"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    return "complex"


def remap_gt(gt, selected_alt_index):
    alleles, sep = parse_gt(gt)
    if not alleles:
        return ".", 0, 0

    out = []
    dosage = 0
    missing = 0
    for allele in alleles:
        if allele == ".":
            out.append(".")
            missing += 1
            continue
        try:
            value = int(allele)
        except ValueError:
            out.append(".")
            missing += 1
            continue
        if value == selected_alt_index:
            out.append("1")
            dosage += 1
        else:
            out.append("0")

    return sep.join(out), dosage, missing


def zygosity(split_gt):
    alleles, _ = parse_gt(split_gt)
    called = [a for a in alleles if a != "."]
    if not called:
        return "missing"
    if len(called) == 1:
        return "hemizygous_alt" if called[0] == "1" else "hemizygous_ref"
    if all(a == "0" for a in called):
        return "hom_ref"
    if all(a == "1" for a in called):
        return "hom_alt"
    if "1" in called:
        return "het"
    return "other"


def split_sample(format_keys, value):
    values = value.split(":")
    if len(values) < len(format_keys):
        values += ["."] * (len(format_keys) - len(values))
    return dict(zip(format_keys, values))


def selected_ad(ad, selected_alt_index):
    if ad in {"", "."}:
        return ".", ".", "."
    values = ad.split(",")
    ref_depth = values[0] if values else "."
    alt_depth = values[selected_alt_index] if len(values) > selected_alt_index else "."
    return f"{ref_depth},{alt_depth}", ref_depth, alt_depth


def safe_int(value):
    try:
        return int(value)
    except Exception:
        return None


vcf_path = resolve_vcf_path()
if not vcf_path.exists():
    raise SystemExit(f"VCF file does not exist: {vcf_path}")

metadata_lines = []
header = []
samples = []
variant_rows = []
genotype_rows = []
mapping_rows = []
vcf_records = []
issues = []

input_records = 0
split_records = 0
multiallelic_records = 0

with vcf_path.open("r", encoding="utf-8", errors="replace") as fh:
    for line_number, raw in enumerate(fh, start=1):
        line = raw.rstrip("\n")

        if line.startswith("##"):
            metadata_lines.append(line)
            continue

        if line.startswith("#CHROM"):
            header = line.lstrip("#").split("\t")
            samples = header[9:] if len(header) > 9 else []
            continue

        if not line.strip():
            continue

        if not header:
            raise SystemExit("VCF records found before #CHROM header")

        fields = line.split("\t")
        if len(fields) < 8:
            issues.append({
                "severity": "ERROR",
                "section": "VCF",
                "item": f"line_{line_number}",
                "message": "Record has fewer than 8 columns",
            })
            continue

        if len(fields) < len(header):
            fields += ["."] * (len(header) - len(fields))

        chrom, pos, original_id, ref, alt_text, qual, filt, info_text = fields[:8]
        format_text = fields[8] if len(fields) > 8 else ""
        sample_values = fields[9:] if len(fields) > 9 else []

        input_records += 1
        alts = alt_text.split(",")
        if len(alts) > 1:
            multiallelic_records += 1

        original_info = parse_info(info_text)
        format_keys = format_text.split(":") if format_text else []

        for split_index, alt in enumerate(alts, start=1):
            norm_pos, norm_ref, norm_alt = normalize_ref_alt(pos, ref, alt)
            split_records += 1

            split_id = original_id if original_id and original_id != "." else f"{chrom}_{norm_pos}_{norm_ref}_{norm_alt}"
            if len(alts) > 1:
                split_id = f"{split_id}_{split_index}"

            variant_id = f"{chrom}:{norm_pos}:{norm_ref}:{norm_alt}"
            remapped_sample_values = []
            allele_count = 0
            called_allele_count = 0
            carrier_count = 0
            missing_genotypes = 0
            depth_values = []
            gq_values = []

            for sample, sample_value in zip(samples, sample_values):
                parsed = split_sample(format_keys, sample_value)
                original_gt = parsed.get("GT", ".")
                split_gt, dosage, missing = remap_gt(original_gt, split_index)

                ref_depth = "."
                alt_depth = "."
                if "AD" in parsed:
                    parsed["AD"], ref_depth, alt_depth = selected_ad(parsed.get("AD", "."), split_index)

                parsed["GT"] = split_gt
                remapped_sample_values.append(":".join(parsed.get(key, ".") for key in format_keys))

                gt_class = zygosity(split_gt)
                if gt_class == "missing":
                    missing_genotypes += 1
                else:
                    called_allele_count += len([a for a in parse_gt(split_gt)[0] if a != "."])

                allele_count += dosage
                if dosage > 0:
                    carrier_count += 1

                dp = parsed.get("DP", ".")
                gq = parsed.get("GQ", ".")
                dp_int = safe_int(dp)
                gq_int = safe_int(gq)
                if dp_int is not None:
                    depth_values.append(dp_int)
                if gq_int is not None:
                    gq_values.append(gq_int)

                genotype_rows.append({
                    "variant_id": variant_id,
                    "original_id": original_id,
                    "sample": sample,
                    "chrom": chrom,
                    "pos": norm_pos,
                    "ref": norm_ref,
                    "alt": norm_alt,
                    "original_gt": original_gt,
                    "split_gt": split_gt,
                    "alt_dosage": dosage,
                    "is_carrier": "yes" if dosage > 0 else "no",
                    "zygosity": gt_class,
                    "ref_depth": ref_depth,
                    "alt_depth": alt_depth,
                    "depth": dp,
                    "genotype_quality": gq,
                })

            split_info = dict(original_info)
            split_info.update({
                "ORIGINAL_ID": original_id if original_id else ".",
                "ORIGINAL_ALT": alt,
                "ORIGINAL_ALT_COUNT": str(len(alts)),
                "SPLIT_INDEX": str(split_index),
                "VARIANT_ID": variant_id,
                "AC": str(allele_count),
                "AN": str(called_allele_count),
            })

            vcf_records.append([
                chrom,
                str(norm_pos),
                split_id,
                norm_ref,
                norm_alt,
                qual,
                filt,
                format_info(split_info),
                format_text,
                *remapped_sample_values,
            ])

            mean_depth = round(sum(depth_values) / len(depth_values), 3) if depth_values else ""
            mean_gq = round(sum(gq_values) / len(gq_values), 3) if gq_values else ""

            variant_rows.append({
                "variant_id": variant_id,
                "split_id": split_id,
                "original_id": original_id,
                "original_record_index": input_records,
                "split_index": split_index,
                "chrom": chrom,
                "pos": norm_pos,
                "ref": norm_ref,
                "alt": norm_alt,
                "qual": qual,
                "filter": filt,
                "variant_type": variant_type(norm_ref, norm_alt),
                "is_multiallelic_split": "yes" if len(alts) > 1 else "no",
                "original_alt": alt,
                "original_alt_count": len(alts),
                "info_gene": original_info.get("GENE", ""),
                "info_effect": original_info.get("EFFECT", ""),
                "allele_count": allele_count,
                "called_allele_count": called_allele_count,
                "carrier_count": carrier_count,
                "missing_genotypes": missing_genotypes,
                "mean_depth": mean_depth,
                "mean_genotype_quality": mean_gq,
                "info": format_info(split_info),
            })

            mapping_rows.append({
                "variant_id": variant_id,
                "split_id": split_id,
                "original_id": original_id,
                "original_record_index": input_records,
                "split_index": split_index,
                "original_chrom": chrom,
                "original_pos": pos,
                "original_ref": ref,
                "original_alt": alt,
                "original_alt_count": len(alts),
                "normalized_chrom": chrom,
                "normalized_pos": norm_pos,
                "normalized_ref": norm_ref,
                "normalized_alt": norm_alt,
            })

if not header:
    raise SystemExit("VCF #CHROM header was not found")
if not variant_rows:
    raise SystemExit("No VCF records were normalized")

with (OUTDIR / "normalized_split_variants.vcf").open("w", encoding="utf-8", newline="") as fh:
    for line in metadata_lines:
        fh.write(line + "\n")
    fh.write('##INFO=<ID=ORIGINAL_ID,Number=1,Type=String,Description="Original VCF record ID before splitting">\n')
    fh.write('##INFO=<ID=ORIGINAL_ALT,Number=1,Type=String,Description="Original ALT allele represented by this split record">\n')
    fh.write('##INFO=<ID=ORIGINAL_ALT_COUNT,Number=1,Type=Integer,Description="Number of ALT alleles in the original record">\n')
    fh.write('##INFO=<ID=SPLIT_INDEX,Number=1,Type=Integer,Description="ALT allele index represented by this split record">\n')
    fh.write('##INFO=<ID=VARIANT_ID,Number=1,Type=String,Description="Canonical CHROM:POS:REF:ALT identifier">\n')
    fh.write("#" + "\t".join(header) + "\n")
    for record in vcf_records:
        fh.write("\t".join(str(value) for value in record) + "\n")

variant_fields = [
    "variant_id", "split_id", "original_id", "original_record_index", "split_index",
    "chrom", "pos", "ref", "alt", "qual", "filter", "variant_type",
    "is_multiallelic_split", "original_alt", "original_alt_count",
    "info_gene", "info_effect", "allele_count", "called_allele_count",
    "carrier_count", "missing_genotypes", "mean_depth", "mean_genotype_quality", "info",
]
genotype_fields = [
    "variant_id", "original_id", "sample", "chrom", "pos", "ref", "alt",
    "original_gt", "split_gt", "alt_dosage", "is_carrier", "zygosity",
    "ref_depth", "alt_depth", "depth", "genotype_quality",
]
mapping_fields = [
    "variant_id", "split_id", "original_id", "original_record_index", "split_index",
    "original_chrom", "original_pos", "original_ref", "original_alt", "original_alt_count",
    "normalized_chrom", "normalized_pos", "normalized_ref", "normalized_alt",
]

write_table(OUTDIR / "normalized_variants.tsv", variant_rows, variant_fields)
write_table(OUTDIR / "genotype_calls.tsv", genotype_rows, genotype_fields)
write_table(OUTDIR / "split_mapping.tsv", mapping_rows, mapping_fields)

if not issues:
    issues = [{
        "severity": "PASS",
        "section": "ALL",
        "item": "",
        "message": "No variant normalization or splitting issues found",
    }]

status = "FAIL" if any(row["severity"] == "ERROR" for row in issues) else "PASS"

write_table(
    OUTDIR / "normalization_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "input_vcf", "value": str(vcf_path)},
    {"metric": "samples", "value": len(samples)},
    {"metric": "input_records", "value": input_records},
    {"metric": "normalized_split_records", "value": split_records},
    {"metric": "multiallelic_records_split", "value": multiallelic_records},
    {"metric": "genotype_call_rows", "value": len(genotype_rows)},
]
write_table(OUTDIR / "normalization_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "normalization_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "input_vcf": str(vcf_path),
        "samples": samples,
        "input_records": input_records,
        "normalized_split_records": split_records,
        "multiallelic_records_split": multiallelic_records,
        "outputs": {
            "normalized_split_vcf": str(OUTDIR / "normalized_split_variants.vcf"),
            "normalized_variants": str(OUTDIR / "normalized_variants.tsv"),
            "genotype_calls": str(OUTDIR / "genotype_calls.tsv"),
            "split_mapping": str(OUTDIR / "split_mapping.tsv"),
            "normalization_summary": str(OUTDIR / "normalization_summary.tsv"),
            "normalization_issues": str(OUTDIR / "normalization_issues.csv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

issue_rows = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['section'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issues
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Normalized and split variants</title></head>
<body>
  <h1>Normalized and split variants</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Input VCF records: <code>{input_records}</code></li>
    <li>Normalized split records: <code>{split_records}</code></li>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Multiallelic records split: <code>{multiallelic_records}</code></li>
    <li>Genotype call rows: <code>{len(genotype_rows)}</code></li>
  </ul>
  <h2>Outputs</h2>
  <ul>
    <li><a href="normalized_split_variants.vcf">normalized_split_variants.vcf</a></li>
    <li><a href="normalized_variants.tsv">normalized_variants.tsv</a></li>
    <li><a href="genotype_calls.tsv">genotype_calls.tsv</a></li>
    <li><a href="split_mapping.tsv">split_mapping.tsv</a></li>
    <li><a href="normalization_summary.tsv">normalization_summary.tsv</a></li>
    <li><a href="normalization_issues.csv">normalization_issues.csv</a></li>
  </ul>
  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr></thead>
    <tbody>{issue_rows}</tbody>
  </table>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Variant normalization and splitting complete.")
print(f"Status: {status}")
print(f"Input VCF records: {input_records}")
print(f"Normalized split records: {split_records}")
print(f"Samples: {len(samples)}")
print(f"Multiallelic records split: {multiallelic_records}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Variant normalization failed. See {OUTDIR / 'normalization_issues.csv'}")