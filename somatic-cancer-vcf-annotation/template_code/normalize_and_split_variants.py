#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("normalize_and_split_variants")
OUTDIR.mkdir(parents=True, exist_ok=True)

DEFAULT_VCF = "input/variants/somatic_variants.vcf"
DEFAULT_METADATA = "input/sample_metadata.tsv"

RESOLVED_INPUTS = Path("validate_somatic_vcf_inputs/resolved_inputs.json")
INPUT_JSON = Path("input.json")
PREPARED_METADATA = Path("prepare_tumor_sample_metadata/prepared_sample_metadata.tsv")


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def load_inputs():
    data = {}

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data.update(json.load(fh))

    if RESOLVED_INPUTS.exists():
        with RESOLVED_INPUTS.open("r", encoding="utf-8") as fh:
            data.update(json.load(fh))

    return {
        "somatic_vcf": Path(input_value(data, "SOMATIC_VCF", DEFAULT_VCF)),
        "sample_metadata": Path(input_value(data, "SAMPLE_METADATA", DEFAULT_METADATA)),
    }


def split_fields(line):
    line = line.rstrip("\n\r")
    if "\t" in line:
        return line.split("\t")
    if "\\t" in line:
        return line.split("\\t")
    return line.split()


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fields,
            delimiter=delimiter,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_info(text):
    info = {}
    if text in {"", "."}:
        return info

    for item in text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = "TRUE"

    return info


def format_info(info):
    fields = []

    for key, value in info.items():
        if value is None or value == "":
            continue
        if value == "TRUE":
            fields.append(str(key))
        else:
            fields.append(f"{key}={value}")

    return ";".join(fields) if fields else "."


def parse_gt(gt):
    if gt in {"", "."}:
        return [], "/"
    sep = "|" if "|" in gt else "/"
    return gt.replace("|", "/").split("/"), sep


def remap_gt(gt, selected_alt_index):
    alleles, sep = parse_gt(gt)
    if not alleles:
        return ".", 0

    out = []
    dosage = 0

    for allele in alleles:
        if allele == ".":
            out.append(".")
            continue

        try:
            value = int(allele)
        except ValueError:
            out.append(".")
            continue

        if value == selected_alt_index:
            out.append("1")
            dosage += 1
        else:
            out.append("0")

    return sep.join(out), dosage


def zygosity(split_gt):
    alleles, _ = parse_gt(split_gt)
    called = [allele for allele in alleles if allele != "."]

    if not called:
        return "missing"
    if len(called) == 1:
        return "hemizygous_alt" if called[0] == "1" else "hemizygous_ref"
    if all(allele == "0" for allele in called):
        return "hom_ref"
    if all(allele == "1" for allele in called):
        return "hom_alt"
    if "1" in called:
        return "het"
    return "other"


def safe_int(value):
    try:
        return int(float(value))
    except Exception:
        return None


def safe_float(value):
    try:
        return float(value)
    except Exception:
        return None


def normalize_ref_alt(pos, ref, alt):
    pos = int(pos)
    ref = ref.upper()
    alt = alt.upper()

    if alt in {"*", "."} or alt.startswith("<") or "[" in alt or "]" in alt:
        return pos, ref, alt

    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]

    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos += 1

    return pos, ref, alt


def variant_type(ref, alt):
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return "symbolic_or_breakend"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnp"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    return "complex"


def split_sample(format_keys, sample_value):
    values = sample_value.split(":")
    if len(values) < len(format_keys):
        values += ["."] * (len(format_keys) - len(values))
    return dict(zip(format_keys, values))


def selected_value(value, selected_alt_index):
    if value in {"", "."}:
        return "."
    values = value.split(",")
    if len(values) >= selected_alt_index:
        return values[selected_alt_index - 1]
    return value


def selected_ad(ad, selected_alt_index):
    if ad in {"", "."}:
        return ".", ".", "."

    values = ad.split(",")
    ref_depth = values[0] if values else "."
    alt_depth = values[selected_alt_index] if len(values) > selected_alt_index else "."

    return f"{ref_depth},{alt_depth}", ref_depth, alt_depth


def infer_af(parsed, ref_depth, alt_depth):
    af = safe_float(parsed.get("AF", "."))

    if af is not None:
        return af

    ref_int = safe_int(ref_depth)
    alt_int = safe_int(alt_depth)

    if ref_int is not None and alt_int is not None and (ref_int + alt_int) > 0:
        return alt_int / (ref_int + alt_int)

    return None


def infer_depth(parsed, ref_depth, alt_depth):
    dp = safe_int(parsed.get("DP", "."))

    if dp is not None:
        return dp

    ref_int = safe_int(ref_depth)
    alt_int = safe_int(alt_depth)

    if ref_int is not None and alt_int is not None:
        return ref_int + alt_int

    return None


def read_metadata(path):
    if PREPARED_METADATA.exists():
        path = PREPARED_METADATA

    if not path.exists():
        return {}, str(path)

    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as fh:
        first = fh.readline()
        delimiter = "\t" if "\t" in first else ","
        fh.seek(0)

        reader = csv.DictReader(fh, delimiter=delimiter)
        metadata = {}

        for row in reader:
            sample = (row.get("sample") or "").strip()
            if not sample:
                continue

            metadata[sample] = {
                "sample": sample,
                "patient_id": (row.get("patient_id") or "").strip(),
                "role": (row.get("role") or "").strip().lower(),
                "tumor_type": (row.get("tumor_type") or "").strip(),
                "matched_normal": (row.get("matched_normal") or "").strip(),
                "purity": (row.get("purity") or "").strip(),
                "ploidy": (row.get("ploidy") or "").strip(),
                "batch": (row.get("batch") or "").strip(),
            }

    return metadata, str(path)


inputs = load_inputs()
vcf_path = inputs["somatic_vcf"]
metadata, metadata_path = read_metadata(inputs["sample_metadata"])

if not vcf_path.exists():
    raise SystemExit(f"Somatic VCF does not exist: {vcf_path}")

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
pass_records = 0
non_pass_records = 0

with vcf_path.open("r", encoding="utf-8-sig", errors="replace") as fh:
    for line_number, raw in enumerate(fh, start=1):
        line = raw.lstrip("\ufeff").rstrip("\n\r")

        if not line.strip():
            continue

        if line.startswith("##"):
            metadata_lines.append(line)
            continue

        if line.startswith("#CHROM"):
            header = split_fields(line.lstrip("#"))
            samples = header[9:] if len(header) > 9 else []
            continue

        if line.startswith("#"):
            continue

        if not header:
            raise SystemExit("VCF records were found before the #CHROM header")

        fields = split_fields(line)

        if len(fields) < 8:
            issues.append({
                "severity": "ERROR",
                "section": "VCF",
                "item": f"line_{line_number}",
                "message": "Record has fewer than 8 VCF columns",
            })
            continue

        if len(fields) < len(header):
            fields += ["."] * (len(header) - len(fields))

        chrom, pos, original_id, ref, alt_text, qual, filt, info_text = fields[:8]
        format_text = fields[8] if len(fields) > 8 else ""
        sample_values = fields[9:] if len(fields) > 9 else []

        input_records += 1

        alts = [alt.strip() for alt in alt_text.split(",") if alt.strip()]
        if len(alts) > 1:
            multiallelic_records += 1

        if filt in {"PASS", "."}:
            pass_records += 1
        else:
            non_pass_records += 1

        original_info = parse_info(info_text)
        format_keys = format_text.split(":") if format_text else []

        if len(sample_values) != len(samples):
            issues.append({
                "severity": "ERROR",
                "section": "VCF",
                "item": f"line_{line_number}",
                "message": "Record sample column count does not match VCF header",
            })
            continue

        for split_index, alt in enumerate(alts, start=1):
            norm_pos, norm_ref, norm_alt = normalize_ref_alt(pos, ref, alt)
            split_records += 1

            variant_id = f"{chrom}:{norm_pos}:{norm_ref}:{norm_alt}"

            split_id = original_id if original_id and original_id != "." else variant_id
            if len(alts) > 1:
                split_id = f"{split_id}_{split_index}"

            split_info = dict(original_info)
            split_info["ORIGINAL_ID"] = original_id if original_id else "."
            split_info["ORIGINAL_ALT"] = alt
            split_info["ORIGINAL_ALT_COUNT"] = str(len(alts))
            split_info["SPLIT_INDEX"] = str(split_index)
            split_info["VARIANT_ID"] = variant_id

            for key in ("TUMOR_AF", "NORMAL_AF", "AF"):
                if key in split_info:
                    split_info[key] = selected_value(split_info[key], split_index)

            remapped_sample_values = []

            tumor_alt_sample_count = 0
            normal_alt_sample_count = 0
            tumor_depth_values = []
            normal_depth_values = []
            tumor_af_values = []
            normal_af_values = []
            tumor_alt_depth_values = []
            normal_alt_depth_values = []

            for sample, sample_value in zip(samples, sample_values):
                parsed = split_sample(format_keys, sample_value)

                original_gt = parsed.get("GT", ".")
                split_gt, alt_dosage = remap_gt(original_gt, split_index)
                parsed["GT"] = split_gt

                ref_depth = "."
                alt_depth = "."

                if "AD" in parsed:
                    parsed["AD"], ref_depth, alt_depth = selected_ad(
                        parsed.get("AD", "."),
                        split_index,
                    )

                if "AF" in parsed:
                    parsed["AF"] = selected_value(parsed.get("AF", "."), split_index)

                depth = infer_depth(parsed, ref_depth, alt_depth)
                af = infer_af(parsed, ref_depth, alt_depth)
                alt_depth_int = safe_int(alt_depth)

                role = metadata.get(sample, {}).get("role", "")
                patient_id = metadata.get(sample, {}).get("patient_id", "")
                tumor_type = metadata.get(sample, {}).get("tumor_type", "")

                is_alt = alt_dosage > 0 or (af is not None and af > 0)

                if role == "tumor":
                    if is_alt:
                        tumor_alt_sample_count += 1
                    if depth is not None:
                        tumor_depth_values.append(depth)
                    if af is not None:
                        tumor_af_values.append(af)
                    if alt_depth_int is not None:
                        tumor_alt_depth_values.append(alt_depth_int)

                elif role == "normal":
                    if is_alt:
                        normal_alt_sample_count += 1
                    if depth is not None:
                        normal_depth_values.append(depth)
                    if af is not None:
                        normal_af_values.append(af)
                    if alt_depth_int is not None:
                        normal_alt_depth_values.append(alt_depth_int)

                genotype_rows.append({
                    "variant_id": variant_id,
                    "split_id": split_id,
                    "sample": sample,
                    "patient_id": patient_id,
                    "role": role,
                    "tumor_type": tumor_type,
                    "chrom": chrom,
                    "pos": norm_pos,
                    "ref": norm_ref,
                    "alt": norm_alt,
                    "original_gt": original_gt,
                    "split_gt": split_gt,
                    "alt_dosage": alt_dosage,
                    "is_alt": "yes" if is_alt else "no",
                    "zygosity": zygosity(split_gt),
                    "ref_depth": ref_depth,
                    "alt_depth": alt_depth,
                    "depth": "" if depth is None else depth,
                    "allele_fraction": "" if af is None else round(af, 5),
                    "genotype_quality": parsed.get("GQ", "."),
                })

                remapped_sample_values.append(
                    ":".join(parsed.get(key, ".") for key in format_keys)
                )

            tumor_af_info = selected_value(original_info.get("TUMOR_AF", "."), split_index)
            normal_af_info = selected_value(original_info.get("NORMAL_AF", "."), split_index)

            max_tumor_af = max(tumor_af_values) if tumor_af_values else safe_float(tumor_af_info)
            max_normal_af = max(normal_af_values) if normal_af_values else safe_float(normal_af_info)

            mean_tumor_depth = (
                round(sum(tumor_depth_values) / len(tumor_depth_values), 3)
                if tumor_depth_values else ""
            )
            mean_normal_depth = (
                round(sum(normal_depth_values) / len(normal_depth_values), 3)
                if normal_depth_values else ""
            )

            max_tumor_alt_depth = max(tumor_alt_depth_values) if tumor_alt_depth_values else ""
            max_normal_alt_depth = max(normal_alt_depth_values) if normal_alt_depth_values else ""

            if max_tumor_af is not None:
                split_info["MAX_TUMOR_AF"] = str(round(max_tumor_af, 5))
            if max_normal_af is not None:
                split_info["MAX_NORMAL_AF"] = str(round(max_normal_af, 5))

            split_info["TUMOR_ALT_SAMPLE_COUNT"] = str(tumor_alt_sample_count)
            split_info["NORMAL_ALT_SAMPLE_COUNT"] = str(normal_alt_sample_count)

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

            variant_rows.append({
                "variant_id": variant_id,
                "split_id": split_id,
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
                "original_chrom": chrom,
                "original_pos": pos,
                "original_id": original_id,
                "original_ref": ref,
                "original_alt": alt,
                "original_alt_count": len(alts),
                "caller": original_info.get("CALLER", ""),
                "somatic_status": original_info.get("SS", ""),
                "tumor_af_info": tumor_af_info,
                "normal_af_info": normal_af_info,
                "tumor_alt_sample_count": tumor_alt_sample_count,
                "normal_alt_sample_count": normal_alt_sample_count,
                "max_tumor_af": "" if max_tumor_af is None else round(max_tumor_af, 5),
                "max_normal_af": "" if max_normal_af is None else round(max_normal_af, 5),
                "max_tumor_alt_depth": max_tumor_alt_depth,
                "max_normal_alt_depth": max_normal_alt_depth,
                "mean_tumor_depth": mean_tumor_depth,
                "mean_normal_depth": mean_normal_depth,
                "info": format_info(split_info),
            })

            mapping_rows.append({
                "variant_id": variant_id,
                "split_id": split_id,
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
    raise SystemExit("No variants were normalized from the somatic VCF")

normalized_vcf = OUTDIR / "normalized_split_variants.vcf"

with normalized_vcf.open("w", encoding="utf-8", newline="") as fh:
    for line in metadata_lines:
        fh.write(line + "\n")

    fh.write('##INFO=<ID=ORIGINAL_ID,Number=1,Type=String,Description="Original VCF ID before splitting">\n')
    fh.write('##INFO=<ID=ORIGINAL_ALT,Number=1,Type=String,Description="ALT allele represented by this split record">\n')
    fh.write('##INFO=<ID=ORIGINAL_ALT_COUNT,Number=1,Type=Integer,Description="Number of ALT alleles in original record">\n')
    fh.write('##INFO=<ID=SPLIT_INDEX,Number=1,Type=Integer,Description="ALT index represented by this split record">\n')
    fh.write('##INFO=<ID=VARIANT_ID,Number=1,Type=String,Description="Canonical CHROM:POS:REF:ALT variant identifier">\n')
    fh.write('##INFO=<ID=MAX_TUMOR_AF,Number=1,Type=Float,Description="Maximum tumor allele fraction across tumor samples">\n')
    fh.write('##INFO=<ID=MAX_NORMAL_AF,Number=1,Type=Float,Description="Maximum normal allele fraction across normal samples">\n')
    fh.write('##INFO=<ID=TUMOR_ALT_SAMPLE_COUNT,Number=1,Type=Integer,Description="Tumor samples with alternate allele evidence">\n')
    fh.write('##INFO=<ID=NORMAL_ALT_SAMPLE_COUNT,Number=1,Type=Integer,Description="Normal samples with alternate allele evidence">\n')
    fh.write("#" + "\t".join(header) + "\n")

    for record in vcf_records:
        fh.write("\t".join(str(value) for value in record) + "\n")

variant_fields = [
    "variant_id",
    "split_id",
    "original_record_index",
    "split_index",
    "chrom",
    "pos",
    "ref",
    "alt",
    "qual",
    "filter",
    "variant_type",
    "is_multiallelic_split",
    "original_chrom",
    "original_pos",
    "original_id",
    "original_ref",
    "original_alt",
    "original_alt_count",
    "caller",
    "somatic_status",
    "tumor_af_info",
    "normal_af_info",
    "tumor_alt_sample_count",
    "normal_alt_sample_count",
    "max_tumor_af",
    "max_normal_af",
    "max_tumor_alt_depth",
    "max_normal_alt_depth",
    "mean_tumor_depth",
    "mean_normal_depth",
    "info",
]

genotype_fields = [
    "variant_id",
    "split_id",
    "sample",
    "patient_id",
    "role",
    "tumor_type",
    "chrom",
    "pos",
    "ref",
    "alt",
    "original_gt",
    "split_gt",
    "alt_dosage",
    "is_alt",
    "zygosity",
    "ref_depth",
    "alt_depth",
    "depth",
    "allele_fraction",
    "genotype_quality",
]

mapping_fields = [
    "variant_id",
    "split_id",
    "original_record_index",
    "split_index",
    "original_chrom",
    "original_pos",
    "original_ref",
    "original_alt",
    "original_alt_count",
    "normalized_chrom",
    "normalized_pos",
    "normalized_ref",
    "normalized_alt",
]

write_table(OUTDIR / "normalized_variants.tsv", variant_rows, variant_fields)
write_table(OUTDIR / "genotype_calls.tsv", genotype_rows, genotype_fields)
write_table(OUTDIR / "sample_variant_evidence.tsv", genotype_rows, genotype_fields)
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
    {"metric": "sample_metadata", "value": metadata_path},
    {"metric": "samples", "value": len(samples)},
    {"metric": "input_records", "value": input_records},
    {"metric": "pass_records", "value": pass_records},
    {"metric": "non_pass_records", "value": non_pass_records},
    {"metric": "normalized_split_records", "value": split_records},
    {"metric": "multiallelic_records_split", "value": multiallelic_records},
    {"metric": "genotype_call_rows", "value": len(genotype_rows)},
]

write_table(OUTDIR / "normalization_summary.tsv", summary_rows, ["metric", "value"])

manifest = {
    "status": status,
    "input_vcf": str(vcf_path),
    "sample_metadata": metadata_path,
    "samples": samples,
    "input_records": input_records,
    "pass_records": pass_records,
    "non_pass_records": non_pass_records,
    "normalized_split_records": split_records,
    "multiallelic_records_split": multiallelic_records,
    "outputs": {
        "normalized_split_vcf": str(normalized_vcf),
        "normalized_variants": str(OUTDIR / "normalized_variants.tsv"),
        "genotype_calls": str(OUTDIR / "genotype_calls.tsv"),
        "sample_variant_evidence": str(OUTDIR / "sample_variant_evidence.tsv"),
        "split_mapping": str(OUTDIR / "split_mapping.tsv"),
        "normalization_summary": str(OUTDIR / "normalization_summary.tsv"),
        "normalization_issues": str(OUTDIR / "normalization_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "normalization_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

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
<head>
  <meta charset="utf-8">
  <title>Somatic variant normalization</title>
</head>
<body>
  <h1>Somatic variant normalization and splitting</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Input VCF records: <code>{input_records}</code></li>
    <li>PASS records: <code>{pass_records}</code></li>
    <li>Non-PASS records: <code>{non_pass_records}</code></li>
    <li>Normalized split records: <code>{split_records}</code></li>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Multiallelic records split: <code>{multiallelic_records}</code></li>
    <li>Sample-variant evidence rows: <code>{len(genotype_rows)}</code></li>
  </ul>
  <h2>Outputs</h2>
  <ul>
    <li><a href="normalized_split_variants.vcf">normalized_split_variants.vcf</a></li>
    <li><a href="normalized_variants.tsv">normalized_variants.tsv</a></li>
    <li><a href="sample_variant_evidence.tsv">sample_variant_evidence.tsv</a></li>
    <li><a href="genotype_calls.tsv">genotype_calls.tsv</a></li>
    <li><a href="split_mapping.tsv">split_mapping.tsv</a></li>
    <li><a href="normalization_summary.tsv">normalization_summary.tsv</a></li>
    <li><a href="normalization_issues.csv">normalization_issues.csv</a></li>
  </ul>
  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr>
    </thead>
    <tbody>
      {issue_rows}
    </tbody>
  </table>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Somatic variant normalization and splitting complete.")
print(f"Status: {status}")
print(f"Input VCF records: {input_records}")
print(f"Normalized split records: {split_records}")
print(f"Samples: {len(samples)}")
print(f"Multiallelic records split: {multiallelic_records}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Somatic variant normalization failed. See {OUTDIR / 'normalization_issues.csv'}")