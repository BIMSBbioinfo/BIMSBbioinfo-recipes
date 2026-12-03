#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("normalize_and_classify_svs")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

NORMALIZED_VCF = OUTDIR / "normalized_structural_variants.vcf"
NORMALIZED_SV_TABLE = OUTDIR / "normalized_structural_variants.tsv"
SAMPLE_EVIDENCE_TABLE = OUTDIR / "structural_variant_sample_evidence.tsv"
BREAKEND_EVENTS_TABLE = OUTDIR / "breakend_events.tsv"
SV_CLASS_SUMMARY = OUTDIR / "sv_class_summary.tsv"
SV_SIZE_SUMMARY = OUTDIR / "sv_size_summary.tsv"
FILTER_SUMMARY = OUTDIR / "sv_filter_summary.tsv"
CALLER_SUMMARY = OUTDIR / "sv_caller_summary.tsv"
SAMPLE_CARRIER_SUMMARY = OUTDIR / "sample_carrier_summary.tsv"
NORMALIZATION_SUMMARY = OUTDIR / "normalization_summary.tsv"
NORMALIZATION_ISSUES = OUTDIR / "normalization_issues.csv"
MANIFEST = OUTDIR / "normalization_manifest.json"
REPORT = OUTDIR / "report.html"

DEFAULT_STRUCTURAL_VCF = "input/variants/structural_variants.vcf"

KNOWN_SVTYPES = {"DEL", "DUP", "INV", "INS", "BND", "TRA", "CNV"}


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_inputs():
    if not INPUT_JSON.exists():
        raise SystemExit("input.json was not found.")

    with INPUT_JSON.open("r", encoding="utf-8-sig") as fh:
        data = json.load(fh)

    return {
        "STRUCTURAL_VCF": str(get_input_value(data, "STRUCTURAL_VCF", DEFAULT_STRUCTURAL_VCF)).strip()
    }


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, item, row, message):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def parse_info(info_text):
    info = {}
    if info_text in ("", "."):
        return info

    for token in info_text.split(";"):
        token = token.strip()
        if not token:
            continue

        if "=" in token:
            key, value = token.split("=", 1)
            info[key] = value
        else:
            info[token] = True

    return info


def parse_int(value):
    try:
        if value in (None, "", "."):
            return None
        return int(float(str(value).split(",")[0]))
    except Exception:
        return None


def parse_float(value):
    try:
        if value in (None, "", "."):
            return None
        return float(str(value).split(",")[0])
    except Exception:
        return None


def parse_format(format_text, sample_text):
    keys = format_text.split(":") if format_text else []
    values = sample_text.split(":") if sample_text else []
    return dict(zip(keys, values))


def parse_support_pair(value):
    if value in (None, "", "."):
        return 0, 0

    parts = str(value).split(",")
    if len(parts) == 1:
        return parse_int(parts[0]) or 0, 0

    ref = parse_int(parts[0]) or 0
    alt = parse_int(parts[1]) or 0
    return ref, alt


def genotype_has_alt(gt):
    if gt in ("", ".", "./.", ".|."):
        return False

    alleles = re.split(r"[\/|]", gt)
    return any(allele not in ("0", ".") for allele in alleles)


def classify_zygosity(gt):
    if gt in ("", ".", "./.", ".|."):
        return "missing"

    alleles = re.split(r"[\/|]", gt)
    non_missing = [allele for allele in alleles if allele != "."]

    if not non_missing:
        return "missing"

    alt_count = sum(allele != "0" for allele in non_missing)

    if alt_count == 0:
        return "reference"
    if alt_count == len(non_missing):
        return "homozygous_alt_or_nonreference"
    if alt_count == 1:
        return "heterozygous"

    return "multiallelic_or_complex"


def infer_svtype(alt, info):
    svtype = str(info.get("SVTYPE", "")).upper().strip()

    if not svtype and alt.startswith("<") and alt.endswith(">"):
        svtype = alt[1:-1].upper()

    if not svtype and ("[" in alt or "]" in alt):
        svtype = "BND"

    return svtype or "NA"


def sv_class(svtype):
    svtype = svtype.upper()

    if svtype == "DEL":
        return "copy_number_loss"
    if svtype in {"DUP", "CNV"}:
        return "copy_number_gain"
    if svtype == "INS":
        return "insertion"
    if svtype == "INV":
        return "inversion"
    if svtype in {"BND", "TRA"}:
        return "translocation_or_breakend"

    return "other_or_unknown"


def precision_class(info):
    if "PRECISE" in info:
        return "precise"
    if "IMPRECISE" in info:
        return "imprecise"
    return "not_reported"


def parse_bnd_mate(alt):
    match = re.search(r"[\[\]]([^:\[\]]+):([0-9]+)[\[\]]", alt)
    if not match:
        return "", ""

    return match.group(1), match.group(2)


def compute_length(pos, end, svlen, svtype):
    if svlen is not None:
        return svlen

    if svtype in {"BND", "TRA"}:
        return None

    if pos is not None and end is not None:
        if svtype == "DEL":
            return -abs(end - pos + 1)
        return abs(end - pos + 1)

    return None


def size_class(length, svtype):
    if svtype in {"BND", "TRA"}:
        return "breakend"
    if length is None:
        return "unknown"

    length = abs(length)

    if length < 1000:
        return "lt_1kb"
    if length < 10000:
        return "1kb_to_10kb"
    if length < 100000:
        return "10kb_to_100kb"

    return "gte_100kb"


def normalized_variant_id(chrom, pos, svtype, end, alt, original_id):
    if original_id and original_id != ".":
        return original_id

    if svtype in {"BND", "TRA"}:
        mate_chrom, mate_pos = parse_bnd_mate(alt)
        mate = f"{mate_chrom}:{mate_pos}" if mate_chrom and mate_pos else "mate_unknown"
        return f"{chrom}:{pos}:{svtype}:{mate}"

    if end:
        return f"{chrom}:{pos}-{end}:{svtype}"

    return f"{chrom}:{pos}:{svtype}"


def carrier_status(sample_rows):
    carriers = [
        row["sample"]
        for row in sample_rows
        if row["has_alt_genotype"] == "yes"
    ]
    return carriers


def read_vcf(path, issues):
    metadata_lines = []
    header = None
    records = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")
            if not line:
                continue

            if line.startswith("##"):
                metadata_lines.append(line)
                continue

            if line.startswith("#CHROM"):
                header = line.split("\t")
                continue

            if line.startswith("#"):
                continue

            if header is None:
                add_issue(issues, "ERROR", "STRUCTURAL_VCF", line_number, "VCF record appears before #CHROM header")
                continue

            parts = line.split("\t")
            if len(parts) != len(header):
                add_issue(
                    issues,
                    "ERROR",
                    "STRUCTURAL_VCF",
                    line_number,
                    f"VCF row has {len(parts)} columns but header has {len(header)}"
                )
                continue

            row = dict(zip(header, parts))
            row["_line_number"] = line_number
            records.append(row)

    if header is None:
        add_issue(issues, "ERROR", "STRUCTURAL_VCF", "", "Missing #CHROM header")
        header = []

    return metadata_lines, header, records


inputs = read_inputs()
vcf_path = Path(inputs["STRUCTURAL_VCF"])

issues = []

if not vcf_path.exists():
    raise SystemExit(f"Structural VCF does not exist: {vcf_path}")

metadata_lines, header, records = read_vcf(vcf_path, issues)

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(NORMALIZATION_ISSUES, issues, ["severity", "item", "row", "message"])
    raise SystemExit(f"Structural VCF parsing failed. See {NORMALIZATION_ISSUES}")

samples = header[9:] if len(header) > 9 else []

normalized_rows = []
sample_evidence_rows = []
breakend_entries = {}

svtype_counts = Counter()
svclass_counts = Counter()
size_counts = Counter()
filter_counts = Counter()
caller_counts = Counter()
precision_counts = Counter()

for record_index, row in enumerate(records, start=1):
    line_number = row["_line_number"]
    chrom = row.get("#CHROM", "")
    pos = parse_int(row.get("POS"))
    original_id = row.get("ID", "")
    ref = row.get("REF", "")
    alt = row.get("ALT", "")
    qual = row.get("QUAL", "")
    filt = row.get("FILTER", "")
    info_text = row.get("INFO", "")
    fmt = row.get("FORMAT", "")

    info = parse_info(info_text)

    svtype = infer_svtype(alt, info)
    end = parse_int(info.get("END"))
    svlen = parse_int(info.get("SVLEN"))
    length = compute_length(pos, end, svlen, svtype)
    abs_length = abs(length) if length is not None else ""
    class_name = sv_class(svtype)
    size_name = size_class(length, svtype)
    precision = precision_class(info)
    caller = str(info.get("CALLER", "not_reported"))
    support = parse_int(info.get("SUPPORT"))
    cipos = str(info.get("CIPOS", ""))
    ciend = str(info.get("CIEND", ""))
    mate_id = str(info.get("MATEID", ""))
    event_id = str(info.get("EVENT", ""))

    mate_chrom, mate_pos = parse_bnd_mate(alt)
    variant_id = normalized_variant_id(chrom, pos, svtype, end, alt, original_id)

    if not event_id:
        event_id = variant_id

    if svtype not in KNOWN_SVTYPES:
        add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, f"Unexpected SVTYPE: {svtype}")

    if svtype not in {"BND", "TRA"} and end is None:
        add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, f"{variant_id} has no END value")

    if svtype in {"BND", "TRA"} and not mate_id:
        add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, f"{variant_id} is a breakend without MATEID")

    per_variant_sample_rows = []

    for sample in samples:
        sample_data = parse_format(fmt, row.get(sample, ""))
        gt = sample_data.get("GT", "")
        dp = parse_int(sample_data.get("DP"))
        pr_ref, pr_alt = parse_support_pair(sample_data.get("PR"))
        sr_ref, sr_alt = parse_support_pair(sample_data.get("SR"))
        ref_support = pr_ref + sr_ref
        alt_support = pr_alt + sr_alt
        total_support = ref_support + alt_support

        support_fraction = ""
        if total_support > 0:
            support_fraction = f"{alt_support / total_support:.6f}"

        has_alt = "yes" if genotype_has_alt(gt) else "no"

        evidence_row = {
            "variant_id": variant_id,
            "original_id": original_id,
            "event_id": event_id,
            "mate_id": mate_id,
            "sample": sample,
            "genotype": gt,
            "zygosity": classify_zygosity(gt),
            "has_alt_genotype": has_alt,
            "depth": dp if dp is not None else "",
            "paired_ref_support": pr_ref,
            "paired_alt_support": pr_alt,
            "split_ref_support": sr_ref,
            "split_alt_support": sr_alt,
            "total_ref_support": ref_support,
            "total_alt_support": alt_support,
            "support_fraction": support_fraction,
            "chrom": chrom,
            "start": pos if pos is not None else "",
            "end": end if end is not None else "",
            "svtype": svtype,
            "sv_class": class_name,
            "size_class": size_name,
            "filter": filt,
            "caller": caller,
            "precision": precision,
        }

        sample_evidence_rows.append(evidence_row)
        per_variant_sample_rows.append(evidence_row)

    carriers = carrier_status(per_variant_sample_rows)

    normalized_row = {
        "variant_id": variant_id,
        "original_id": original_id,
        "record_index": record_index,
        "vcf_row": line_number,
        "event_id": event_id,
        "mate_id": mate_id,
        "chrom": chrom,
        "start": pos if pos is not None else "",
        "end": end if end is not None else "",
        "ref": ref,
        "alt": alt,
        "svtype": svtype,
        "sv_class": class_name,
        "length_bp": length if length is not None else "",
        "abs_length_bp": abs_length,
        "size_class": size_name,
        "qual": qual,
        "filter": filt,
        "caller": caller,
        "precision": precision,
        "cipos": cipos,
        "ciend": ciend,
        "support": support if support is not None else "",
        "mate_chrom": mate_chrom,
        "mate_pos": mate_pos,
        "sample_count": len(samples),
        "carrier_sample_count": len(carriers),
        "carrier_samples": ";".join(carriers),
        "is_breakend": "yes" if svtype in {"BND", "TRA"} else "no",
        "info": info_text,
    }

    normalized_rows.append(normalized_row)

    if svtype in {"BND", "TRA"}:
        breakend_entries[variant_id] = normalized_row

    svtype_counts[svtype] += 1
    svclass_counts[class_name] += 1
    size_counts[size_name] += 1
    filter_counts[filt or "NA"] += 1
    caller_counts[caller] += 1
    precision_counts[precision] += 1

# Copy the VCF as the normalized VCF artifact. The tabular outputs carry
# the normalized event model used by downstream nodes.
shutil.copyfile(vcf_path, NORMALIZED_VCF)

breakend_rows = []
for variant_id, row in sorted(breakend_entries.items()):
    mate_id = row["mate_id"]
    mate_status = "mate_found" if mate_id in breakend_entries else "mate_missing"

    if mate_id and mate_id not in breakend_entries:
        add_issue(issues, "WARNING", "BREAKEND", variant_id, f"Mate breakend was not found: {mate_id}")

    breakend_rows.append({
        "event_id": row["event_id"],
        "variant_id": variant_id,
        "mate_id": mate_id,
        "mate_status": mate_status,
        "chrom": row["chrom"],
        "start": row["start"],
        "mate_chrom": row["mate_chrom"],
        "mate_pos": row["mate_pos"],
        "carrier_sample_count": row["carrier_sample_count"],
        "carrier_samples": row["carrier_samples"],
        "caller": row["caller"],
        "precision": row["precision"],
        "filter": row["filter"],
    })

sample_summary = {}
for sample in samples:
    rows = [row for row in sample_evidence_rows if row["sample"] == sample]
    carrier_rows = [row for row in rows if row["has_alt_genotype"] == "yes"]

    sample_summary[sample] = {
        "sample": sample,
        "variants_evaluated": len(rows),
        "carrier_variants": len(carrier_rows),
        "del_carriers": sum(row["svtype"] == "DEL" for row in carrier_rows),
        "dup_carriers": sum(row["svtype"] == "DUP" for row in carrier_rows),
        "inv_carriers": sum(row["svtype"] == "INV" for row in carrier_rows),
        "ins_carriers": sum(row["svtype"] == "INS" for row in carrier_rows),
        "bnd_or_tra_carriers": sum(row["svtype"] in {"BND", "TRA"} for row in carrier_rows),
        "pass_filter_carriers": sum(row["filter"] in {"PASS", ".", ""} for row in carrier_rows),
        "non_pass_filter_carriers": sum(row["filter"] not in {"PASS", ".", ""} for row in carrier_rows),
        "mean_alt_support": "",
        "mean_support_fraction": "",
    }

    alt_support_values = [
        int(row["total_alt_support"])
        for row in carrier_rows
        if str(row["total_alt_support"]).strip() != ""
    ]

    support_fraction_values = []
    for row in carrier_rows:
        try:
            if row["support_fraction"] != "":
                support_fraction_values.append(float(row["support_fraction"]))
        except Exception:
            pass

    if alt_support_values:
        sample_summary[sample]["mean_alt_support"] = f"{sum(alt_support_values) / len(alt_support_values):.3f}"

    if support_fraction_values:
        sample_summary[sample]["mean_support_fraction"] = f"{sum(support_fraction_values) / len(support_fraction_values):.6f}"

sample_summary_rows = [sample_summary[sample] for sample in sorted(sample_summary)]

normalized_fields = [
    "variant_id",
    "original_id",
    "record_index",
    "vcf_row",
    "event_id",
    "mate_id",
    "chrom",
    "start",
    "end",
    "ref",
    "alt",
    "svtype",
    "sv_class",
    "length_bp",
    "abs_length_bp",
    "size_class",
    "qual",
    "filter",
    "caller",
    "precision",
    "cipos",
    "ciend",
    "support",
    "mate_chrom",
    "mate_pos",
    "sample_count",
    "carrier_sample_count",
    "carrier_samples",
    "is_breakend",
    "info",
]

sample_evidence_fields = [
    "variant_id",
    "original_id",
    "event_id",
    "mate_id",
    "sample",
    "genotype",
    "zygosity",
    "has_alt_genotype",
    "depth",
    "paired_ref_support",
    "paired_alt_support",
    "split_ref_support",
    "split_alt_support",
    "total_ref_support",
    "total_alt_support",
    "support_fraction",
    "chrom",
    "start",
    "end",
    "svtype",
    "sv_class",
    "size_class",
    "filter",
    "caller",
    "precision",
]

write_tsv(NORMALIZED_SV_TABLE, normalized_rows, normalized_fields)
write_tsv(SAMPLE_EVIDENCE_TABLE, sample_evidence_rows, sample_evidence_fields)

write_tsv(
    BREAKEND_EVENTS_TABLE,
    breakend_rows,
    [
        "event_id",
        "variant_id",
        "mate_id",
        "mate_status",
        "chrom",
        "start",
        "mate_chrom",
        "mate_pos",
        "carrier_sample_count",
        "carrier_samples",
        "caller",
        "precision",
        "filter",
    ],
)

write_tsv(
    SV_CLASS_SUMMARY,
    [{"sv_class": key, "variant_count": value} for key, value in sorted(svclass_counts.items())],
    ["sv_class", "variant_count"],
)

write_tsv(
    SV_SIZE_SUMMARY,
    [{"size_class": key, "variant_count": value} for key, value in sorted(size_counts.items())],
    ["size_class", "variant_count"],
)

write_tsv(
    FILTER_SUMMARY,
    [{"filter": key, "variant_count": value} for key, value in sorted(filter_counts.items())],
    ["filter", "variant_count"],
)

write_tsv(
    CALLER_SUMMARY,
    [{"caller": key, "variant_count": value} for key, value in sorted(caller_counts.items())],
    ["caller", "variant_count"],
)

write_tsv(
    SAMPLE_CARRIER_SUMMARY,
    sample_summary_rows,
    [
        "sample",
        "variants_evaluated",
        "carrier_variants",
        "del_carriers",
        "dup_carriers",
        "inv_carriers",
        "ins_carriers",
        "bnd_or_tra_carriers",
        "pass_filter_carriers",
        "non_pass_filter_carriers",
        "mean_alt_support",
        "mean_support_fraction",
    ],
)

write_csv(NORMALIZATION_ISSUES, issues, ["severity", "item", "row", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "input_vcf", "value": str(vcf_path)},
    {"metric": "records", "value": len(records)},
    {"metric": "normalized_variants", "value": len(normalized_rows)},
    {"metric": "samples", "value": len(samples)},
    {"metric": "sample_evidence_rows", "value": len(sample_evidence_rows)},
    {"metric": "carrier_sample_variant_rows", "value": sum(row["has_alt_genotype"] == "yes" for row in sample_evidence_rows)},
    {"metric": "breakend_records", "value": len(breakend_rows)},
    {"metric": "del_records", "value": svtype_counts["DEL"]},
    {"metric": "dup_records", "value": svtype_counts["DUP"]},
    {"metric": "inv_records", "value": svtype_counts["INV"]},
    {"metric": "ins_records", "value": svtype_counts["INS"]},
    {"metric": "bnd_records", "value": svtype_counts["BND"] + svtype_counts["TRA"]},
    {"metric": "pass_filter_records", "value": filter_counts["PASS"]},
    {"metric": "non_pass_filter_records", "value": sum(count for key, count in filter_counts.items() if key != "PASS")},
    {"metric": "errors", "value": error_count},
    {"metric": "warnings", "value": warning_count},
]

write_tsv(NORMALIZATION_SUMMARY, summary_rows, ["metric", "value"])

manifest = {
    "status": status,
    "inputs": {
        "structural_vcf": str(vcf_path),
    },
    "outputs": {
        "normalized_structural_variants_vcf": str(NORMALIZED_VCF),
        "normalized_structural_variants": str(NORMALIZED_SV_TABLE),
        "sample_evidence": str(SAMPLE_EVIDENCE_TABLE),
        "breakend_events": str(BREAKEND_EVENTS_TABLE),
        "sv_class_summary": str(SV_CLASS_SUMMARY),
        "sv_size_summary": str(SV_SIZE_SUMMARY),
        "sv_filter_summary": str(FILTER_SUMMARY),
        "sv_caller_summary": str(CALLER_SUMMARY),
        "sample_carrier_summary": str(SAMPLE_CARRIER_SUMMARY),
        "normalization_summary": str(NORMALIZATION_SUMMARY),
        "normalization_issues": str(NORMALIZATION_ISSUES),
        "report": str(REPORT),
    },
}

with MANIFEST.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

class_html = []
for key, value in sorted(svtype_counts.items()):
    class_html.append(f"<li>{html.escape(key)}: <code>{value}</code></li>")

sample_html = []
for row in sample_summary_rows:
    sample_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(str(row['carrier_variants']))}</td>"
        f"<td>{html.escape(str(row['del_carriers']))}</td>"
        f"<td>{html.escape(str(row['dup_carriers']))}</td>"
        f"<td>{html.escape(str(row['inv_carriers']))}</td>"
        f"<td>{html.escape(str(row['ins_carriers']))}</td>"
        f"<td>{html.escape(str(row['bnd_or_tra_carriers']))}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Normalize and classify structural variants</title>
</head>
<body>
  <h1>Normalize and classify structural variants</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>SV Types</h2>
  <ul>
    {''.join(class_html)}
  </ul>

  <h2>Sample Carrier Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Carrier SVs</th>
        <th>DEL</th>
        <th>DUP</th>
        <th>INV</th>
        <th>INS</th>
        <th>BND/TRA</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_html)}
    </tbody>
  </table>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="normalized_structural_variants.tsv">normalized_structural_variants.tsv</a></li>
    <li><a href="structural_variant_sample_evidence.tsv">structural_variant_sample_evidence.tsv</a></li>
    <li><a href="breakend_events.tsv">breakend_events.tsv</a></li>
    <li><a href="sv_class_summary.tsv">sv_class_summary.tsv</a></li>
    <li><a href="sv_size_summary.tsv">sv_size_summary.tsv</a></li>
    <li><a href="sample_carrier_summary.tsv">sample_carrier_summary.tsv</a></li>
    <li><a href="normalization_summary.tsv">normalization_summary.tsv</a></li>
    <li><a href="normalization_issues.csv">normalization_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT.write_text(report_html, encoding="utf-8")

print("Structural variant normalization and classification complete.")
print(f"Status: {status}")
print(f"Records: {len(records)}")
print(f"Normalized variants: {len(normalized_rows)}")
print(f"Samples: {len(samples)}")
print(f"Carrier sample-variant rows: {sum(row['has_alt_genotype'] == 'yes' for row in sample_evidence_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"SV normalization failed. See {NORMALIZATION_ISSUES}")