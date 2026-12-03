#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("annotate_and_parse_mutations")
OUTDIR.mkdir(parents=True, exist_ok=True)

ANNOTATED_MUTATIONS = OUTDIR / "annotated_mutations.tsv"
ANNOTATED_ALLELES = OUTDIR / "annotated_allele_observations.tsv"
ANNOTATED_TRACKED = OUTDIR / "annotated_tracked_mutations.tsv"
SIGNATURE_OBSERVATIONS = OUTDIR / "signature_mutation_observations.tsv"
MUTATION_MATRIX = OUTDIR / "mutation_alt_fraction_matrix.tsv"
SAMPLE_SUMMARY = OUTDIR / "mutation_summary_by_sample.tsv"
GENE_SUMMARY = OUTDIR / "mutation_summary_by_gene.tsv"
ISSUES_CSV = OUTDIR / "mutation_annotation_issues.csv"
SUMMARY_JSON = OUTDIR / "annotate_and_parse_mutations_summary.json"
REPORT_HTML = OUTDIR / "report.html"


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def read_tsv(path):
    if not path.exists():
        return []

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


def to_int(value, default=0):
    try:
        if value in ("", None):
            return default
        return int(float(value))
    except (TypeError, ValueError):
        return default


def to_float(value, default=0.0):
    try:
        if value in ("", None):
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def read_fasta(path):
    records = {}
    name = None
    seq_parts = []

    if not path.exists():
        return records

    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq_parts).upper()

                name = line[1:].split(None, 1)[0]
                seq_parts = []
            else:
                seq_parts.append(line)

    if name is not None:
        records[name] = "".join(seq_parts).upper()

    return records


def reverse_complement(seq):
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def translate(codon):
    codon = codon.upper()
    if len(codon) != 3 or any(base not in "ACGT" for base in codon):
        return "X"
    return CODON_TABLE.get(codon, "X")


def parse_mutation_id(mutation_id):
    match = re.match(r"^([ACGTN])([0-9]+)([ACGTN])$", mutation_id or "")
    if not match:
        return None

    return {
        "ref": match.group(1),
        "position": int(match.group(2)),
        "alt": match.group(3),
    }


def mutation_type(ref, alt):
    ref = (ref or "").upper()
    alt = (alt or "").upper()

    if alt.startswith("+"):
        return "insertion"
    if alt.startswith("-") or alt == "*":
        return "deletion"
    if len(ref) == 1 and len(alt) == 1 and ref in "ACGTN" and alt in "ACGTN":
        return "snv"
    return "other"


def load_reference_path():
    for manifest_path in [
        Path("build_bwa_reference_index/bwa_reference_index_manifest.json"),
        Path("check_sarscov2_reference_resources/resource_manifest.json"),
    ]:
        if not manifest_path.exists():
            continue

        with manifest_path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        if "reference_fasta" in data:
            return Path(data["reference_fasta"])

        value = data.get("inputs", {}).get("reference_fasta")
        if value:
            return Path(value)

    if Path("input.json").exists():
        with Path("input.json").open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        value = data.get("REFERENCE_FASTA", "input/reference/NC_045512.2.fasta")
        if isinstance(value, dict):
            value = value.get("value", value.get("path", "input/reference/NC_045512.2.fasta"))
        return Path(value)

    return Path("input/reference/NC_045512.2.fasta")


def load_features():
    rows = read_tsv(Path("check_sarscov2_reference_resources/annotation_features.tsv"))
    features = []

    for row in rows:
        features.append({
            "seqid": row.get("seqid", ""),
            "type": row.get("type", ""),
            "start": to_int(row.get("start")),
            "end": to_int(row.get("end")),
            "strand": row.get("strand", "+"),
            "id": row.get("id", ""),
            "parent": row.get("parent", ""),
            "gene": row.get("gene", "") or row.get("name", ""),
            "name": row.get("name", "") or row.get("gene", ""),
            "product": row.get("product", ""),
        })

    return features


def load_signature_metadata():
    rows = read_tsv(Path("check_sarscov2_reference_resources/signature_mutations.tsv"))
    if not rows:
        rows = read_tsv(Path("input/reference/signature_mutations.tsv"))

    by_mutation = defaultdict(lambda: {
        "lineages": set(),
        "gene": "",
        "protein_change": "",
        "signature_weight": "",
        "genome_position": "",
        "expected_ref": "",
        "expected_alt": "",
    })

    for row in rows:
        mutation_id = (row.get("mutation_id") or "").strip()
        if not mutation_id:
            continue

        entry = by_mutation[mutation_id]
        if row.get("lineage"):
            entry["lineages"].add(row["lineage"])
        if row.get("gene"):
            entry["gene"] = row["gene"]
        if row.get("protein_change"):
            entry["protein_change"] = row["protein_change"]
        if row.get("signature_weight"):
            entry["signature_weight"] = row["signature_weight"]
        if row.get("genome_position"):
            entry["genome_position"] = row["genome_position"]
        if row.get("ref"):
            entry["expected_ref"] = row["ref"].upper()
        if row.get("alt"):
            entry["expected_alt"] = row["alt"].upper()

    return by_mutation


def find_overlapping_features(features, contig, position):
    overlaps = []
    for feature in features:
        if feature["seqid"] != contig:
            continue
        if feature["start"] <= position <= feature["end"]:
            overlaps.append(feature)
    return overlaps


def choose_primary_feature(overlaps):
    if not overlaps:
        return None

    for feature_type in ["CDS", "gene", "five_prime_UTR", "three_prime_UTR"]:
        typed = [feature for feature in overlaps if feature["type"] == feature_type]
        if typed:
            return typed[0]

    return overlaps[0]


def coding_consequence(row, cds_feature, reference_sequences):
    contig = row.get("contig", "")
    position = to_int(row.get("position_1based"))
    ref = (row.get("ref") or "").upper()
    alt = (row.get("alt") or "").upper()

    if mutation_type(ref, alt) != "snv":
        return {
            "codon_position": "",
            "ref_codon": "",
            "alt_codon": "",
            "aa_position": "",
            "ref_aa": "",
            "alt_aa": "",
            "predicted_protein_change": "",
            "predicted_effect": "coding_indel_or_complex" if cds_feature else "",
        }

    seq = reference_sequences.get(contig, "")
    if not seq or cds_feature is None:
        return {
            "codon_position": "",
            "ref_codon": "",
            "alt_codon": "",
            "aa_position": "",
            "ref_aa": "",
            "alt_aa": "",
            "predicted_protein_change": "",
            "predicted_effect": "",
        }

    start = cds_feature["start"]
    end = cds_feature["end"]
    strand = cds_feature.get("strand", "+")
    gene = cds_feature.get("gene", "") or cds_feature.get("name", "")

    if strand == "-":
        offset = end - position
        codon_end = end - (offset // 3) * 3
        codon_start = codon_end - 2
    else:
        offset = position - start
        codon_start = start + (offset // 3) * 3
        codon_end = codon_start + 2

    if codon_start < 1 or codon_end > len(seq):
        return {
            "codon_position": "",
            "ref_codon": "",
            "alt_codon": "",
            "aa_position": "",
            "ref_aa": "",
            "alt_aa": "",
            "predicted_protein_change": "",
            "predicted_effect": "codon_out_of_bounds",
        }

    genomic_codon = list(seq[codon_start - 1:codon_end])
    within_codon_index = position - codon_start

    if within_codon_index < 0 or within_codon_index > 2:
        return {
            "codon_position": "",
            "ref_codon": "",
            "alt_codon": "",
            "aa_position": "",
            "ref_aa": "",
            "alt_aa": "",
            "predicted_protein_change": "",
            "predicted_effect": "codon_position_error",
        }

    ref_codon_genomic = "".join(genomic_codon)
    genomic_codon[within_codon_index] = alt
    alt_codon_genomic = "".join(genomic_codon)

    if strand == "-":
        ref_codon = reverse_complement(ref_codon_genomic)
        alt_codon = reverse_complement(alt_codon_genomic)
    else:
        ref_codon = ref_codon_genomic
        alt_codon = alt_codon_genomic

    ref_aa = translate(ref_codon)
    alt_aa = translate(alt_codon)
    aa_position = offset // 3 + 1

    if ref_aa == alt_aa:
        effect = "synonymous"
    elif alt_aa == "*":
        effect = "stop_gained"
    elif ref_aa == "*":
        effect = "stop_lost"
    else:
        effect = "missense"

    return {
        "codon_position": codon_start,
        "ref_codon": ref_codon,
        "alt_codon": alt_codon,
        "aa_position": aa_position,
        "ref_aa": ref_aa,
        "alt_aa": alt_aa,
        "predicted_protein_change": f"{gene}:{ref_aa}{aa_position}{alt_aa}" if gene else f"{ref_aa}{aa_position}{alt_aa}",
        "predicted_effect": effect,
    }


def annotate_row(row, features, reference_sequences, signature_metadata):
    contig = row.get("contig", "")
    position = to_int(row.get("position_1based"))
    ref = (row.get("ref") or row.get("expected_ref") or "").upper()
    alt = (row.get("alt") or row.get("expected_alt") or "").upper()
    mutation_id = row.get("mutation_id") or f"{ref}{position}{alt}"

    overlaps = find_overlapping_features(features, contig, position)
    primary = choose_primary_feature(overlaps)
    cds = choose_primary_feature([feature for feature in overlaps if feature["type"] == "CDS"])

    feature_types = ";".join(sorted(set(feature["type"] for feature in overlaps)))
    genes = ";".join(sorted(set((feature.get("gene") or feature.get("name") or "") for feature in overlaps if (feature.get("gene") or feature.get("name")))))

    if primary:
        region = primary["type"]
        gene = primary.get("gene", "") or primary.get("name", "")
        product = primary.get("product", "")
    else:
        region = "intergenic"
        gene = ""
        product = ""

    signature = signature_metadata.get(mutation_id, None)
    is_signature = "yes" if signature else "no"
    lineages = ";".join(sorted(signature["lineages"])) if signature else ""

    consequence = coding_consequence(
        {
            "contig": contig,
            "position_1based": position,
            "ref": ref,
            "alt": alt,
        },
        cds,
        reference_sequences,
    )

    protein_change = ""
    if signature and signature.get("protein_change"):
        protein_change = signature["protein_change"]
    elif consequence.get("predicted_protein_change"):
        protein_change = consequence["predicted_protein_change"]

    annotated = dict(row)
    annotated.update({
        "mutation_id": mutation_id,
        "variant_type": mutation_type(ref, alt),
        "region": region,
        "overlapping_feature_types": feature_types,
        "gene": gene or genes,
        "genes_all": genes,
        "product": product,
        "is_signature_mutation": is_signature,
        "signature_lineages": lineages,
        "signature_weight": signature.get("signature_weight", "") if signature else "",
        "protein_change": protein_change,
        "predicted_effect": consequence.get("predicted_effect", ""),
        "codon_position": consequence.get("codon_position", ""),
        "ref_codon": consequence.get("ref_codon", ""),
        "alt_codon": consequence.get("alt_codon", ""),
        "aa_position": consequence.get("aa_position", ""),
        "ref_aa": consequence.get("ref_aa", ""),
        "alt_aa": consequence.get("alt_aa", ""),
    })

    return annotated


def html_table(rows, fields, max_rows=80):
    if not rows:
        return "<p>No rows.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
        + suffix
    )


issues = []

variant_calls_path = Path("call_sarscov2_variants/per_sample_variant_calls.tsv")
allele_observations_path = Path("call_sarscov2_variants/all_allele_observations.tsv")
tracked_calls_path = Path("call_sarscov2_variants/tracked_mutation_calls.tsv")

if not allele_observations_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(allele_observations_path),
        "issue": "Allele observation table does not exist",
    })

if not tracked_calls_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(tracked_calls_path),
        "issue": "Tracked mutation call table does not exist",
    })

features = load_features()
if not features:
    issues.append({
        "severity": "ERROR",
        "file": "check_sarscov2_reference_resources/annotation_features.tsv",
        "issue": "Annotation feature table is missing or empty",
    })

reference_path = load_reference_path()
reference_sequences = read_fasta(reference_path)
if not reference_sequences:
    issues.append({
        "severity": "WARNING",
        "file": str(reference_path),
        "issue": "Reference sequence unavailable; coding effects will be incomplete",
    })

signature_metadata = load_signature_metadata()

if issues and any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])
    raise SystemExit(f"SARS-CoV-2 mutation annotation setup failed. See {ISSUES_CSV}")

variant_rows = read_tsv(variant_calls_path)
allele_rows = read_tsv(allele_observations_path)
tracked_rows = read_tsv(tracked_calls_path)

annotated_variants = [
    annotate_row(row, features, reference_sequences, signature_metadata)
    for row in variant_rows
]

annotated_alleles = [
    annotate_row(row, features, reference_sequences, signature_metadata)
    for row in allele_rows
]

annotated_tracked = []
for row in tracked_rows:
    ref = (row.get("expected_ref") or "").upper()
    alt = (row.get("expected_alt") or "").upper()
    mutation_id = row.get("mutation_id") or f"{ref}{row.get('position_1based', '')}{alt}"

    contig = ""
    if reference_sequences:
        contig = next(iter(reference_sequences.keys()))

    converted = dict(row)
    converted.update({
        "contig": contig,
        "ref": ref,
        "alt": alt,
        "mutation_id": mutation_id,
    })

    annotated = annotate_row(converted, features, reference_sequences, signature_metadata)
    annotated["observed"] = "yes" if to_int(row.get("alt_count")) > 0 else "no"
    annotated["passes_call_threshold"] = "yes" if row.get("filter") == "PASS" else "no"
    annotated_tracked.append(annotated)

signature_rows = []
for row in annotated_tracked:
    if row.get("is_signature_mutation") == "yes":
        signature_rows.append({
            "sample": row.get("sample", ""),
            "mutation_id": row.get("mutation_id", ""),
            "position_1based": row.get("position_1based", ""),
            "expected_ref": row.get("expected_ref", row.get("ref", "")),
            "expected_alt": row.get("expected_alt", row.get("alt", "")),
            "depth": row.get("depth", ""),
            "alt_count": row.get("alt_count", ""),
            "alt_fraction": row.get("alt_fraction", ""),
            "filter": row.get("filter", ""),
            "observed": row.get("observed", ""),
            "passes_call_threshold": row.get("passes_call_threshold", ""),
            "gene": row.get("gene", ""),
            "protein_change": row.get("protein_change", ""),
            "signature_lineages": row.get("signature_lineages", ""),
            "signature_weight": row.get("signature_weight", ""),
        })

samples = sorted(set(row.get("sample", "") for row in annotated_alleles + annotated_tracked if row.get("sample", "")))

sample_summary_rows = []
for sample in samples:
    sample_variants = [row for row in annotated_variants if row.get("sample") == sample]
    sample_alleles = [row for row in annotated_alleles if row.get("sample") == sample]
    sample_tracked = [row for row in annotated_tracked if row.get("sample") == sample]
    sample_signature = [row for row in signature_rows if row.get("sample") == sample]

    sample_summary_rows.append({
        "sample": sample,
        "passing_mutations": len(sample_variants),
        "observed_nonreference_alleles": len(sample_alleles),
        "passing_signature_mutations": sum(1 for row in sample_signature if row.get("passes_call_threshold") == "yes"),
        "observed_signature_mutations": sum(1 for row in sample_signature if row.get("observed") == "yes"),
        "tracked_sites_total": len(sample_tracked),
        "tracked_sites_observed": sum(1 for row in sample_tracked if row.get("observed") == "yes"),
        "tracked_sites_passing": sum(1 for row in sample_tracked if row.get("passes_call_threshold") == "yes"),
        "genes_with_passing_mutations": len(set(row.get("gene", "") for row in sample_variants if row.get("gene", ""))),
        "lineages_with_signature_evidence": len(set(
            lineage
            for row in sample_signature
            if row.get("observed") == "yes"
            for lineage in row.get("signature_lineages", "").split(";")
            if lineage
        )),
    })

gene_counter = defaultdict(lambda: Counter())
for row in annotated_variants:
    gene = row.get("gene", "") or "intergenic"
    gene_counter[gene]["passing_mutations"] += 1
    gene_counter[gene]["samples"] += 0
    gene_counter[gene][f"sample::{row.get('sample', '')}"] += 1
    if row.get("is_signature_mutation") == "yes":
        gene_counter[gene]["signature_mutations"] += 1

gene_summary_rows = []
for gene, counts in sorted(gene_counter.items()):
    sample_count = sum(1 for key, value in counts.items() if key.startswith("sample::") and value > 0)
    gene_summary_rows.append({
        "gene": gene,
        "passing_mutations": counts["passing_mutations"],
        "signature_mutations": counts["signature_mutations"],
        "sample_count": sample_count,
    })

matrix_mutations = sorted(set(row.get("mutation_id", "") for row in annotated_tracked if row.get("mutation_id", "")))
matrix_rows = []
for sample in samples:
    row = {"sample": sample}
    by_mutation = {
        item.get("mutation_id", ""): item
        for item in annotated_tracked
        if item.get("sample") == sample
    }

    for mutation_id in matrix_mutations:
        row[mutation_id] = by_mutation.get(mutation_id, {}).get("alt_fraction", 0)

    matrix_rows.append(row)

annotated_fields = [
    "sample",
    "contig",
    "position_1based",
    "ref",
    "alt",
    "mutation_id",
    "variant_type",
    "depth",
    "ref_count",
    "alt_count",
    "alt_fraction",
    "filter",
    "region",
    "overlapping_feature_types",
    "gene",
    "genes_all",
    "product",
    "is_signature_mutation",
    "signature_lineages",
    "signature_weight",
    "protein_change",
    "predicted_effect",
    "codon_position",
    "ref_codon",
    "alt_codon",
    "aa_position",
    "ref_aa",
    "alt_aa",
]

tracked_fields = [
    "sample",
    "contig",
    "position_1based",
    "mutation_id",
    "expected_ref",
    "expected_alt",
    "depth",
    "alt_count",
    "alt_fraction",
    "filter",
    "observed",
    "passes_call_threshold",
    "region",
    "gene",
    "product",
    "is_signature_mutation",
    "signature_lineages",
    "signature_weight",
    "protein_change",
    "predicted_effect",
]

write_tsv(ANNOTATED_MUTATIONS, annotated_variants, annotated_fields)
write_tsv(ANNOTATED_ALLELES, annotated_alleles, annotated_fields)
write_tsv(ANNOTATED_TRACKED, annotated_tracked, tracked_fields)
write_tsv(
    SIGNATURE_OBSERVATIONS,
    signature_rows,
    [
        "sample",
        "mutation_id",
        "position_1based",
        "expected_ref",
        "expected_alt",
        "depth",
        "alt_count",
        "alt_fraction",
        "filter",
        "observed",
        "passes_call_threshold",
        "gene",
        "protein_change",
        "signature_lineages",
        "signature_weight",
    ],
)
write_tsv(MUTATION_MATRIX, matrix_rows, ["sample"] + matrix_mutations)
write_tsv(
    SAMPLE_SUMMARY,
    sample_summary_rows,
    [
        "sample",
        "passing_mutations",
        "observed_nonreference_alleles",
        "passing_signature_mutations",
        "observed_signature_mutations",
        "tracked_sites_total",
        "tracked_sites_observed",
        "tracked_sites_passing",
        "genes_with_passing_mutations",
        "lineages_with_signature_evidence",
    ],
)
write_tsv(
    GENE_SUMMARY,
    gene_summary_rows,
    [
        "gene",
        "passing_mutations",
        "signature_mutations",
        "sample_count",
    ],
)

write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

summary = {
    "status": status,
    "sample_count": len(samples),
    "passing_annotated_mutations": len(annotated_variants),
    "annotated_allele_observations": len(annotated_alleles),
    "annotated_tracked_mutations": len(annotated_tracked),
    "signature_observation_rows": len(signature_rows),
    "genes_with_passing_mutations": len(gene_summary_rows),
    "reference_fasta": str(reference_path),
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "annotated_mutations": str(ANNOTATED_MUTATIONS),
        "annotated_allele_observations": str(ANNOTATED_ALLELES),
        "annotated_tracked_mutations": str(ANNOTATED_TRACKED),
        "signature_mutation_observations": str(SIGNATURE_OBSERVATIONS),
        "mutation_alt_fraction_matrix": str(MUTATION_MATRIX),
        "mutation_summary_by_sample": str(SAMPLE_SUMMARY),
        "mutation_summary_by_gene": str(GENE_SUMMARY),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 mutation annotation</title>
</head>
<body>
  <h1>SARS-CoV-2 mutation annotation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Passing annotated mutations: <code>{len(annotated_variants)}</code></li>
    <li>Annotated allele observations: <code>{len(annotated_alleles)}</code></li>
    <li>Tracked mutation rows: <code>{len(annotated_tracked)}</code></li>
    <li>Signature observation rows: <code>{len(signature_rows)}</code></li>
    <li>Genes with passing mutations: <code>{len(gene_summary_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Sample Summary</h2>
  {html_table(sample_summary_rows, ["sample", "passing_mutations", "observed_nonreference_alleles", "observed_signature_mutations", "passing_signature_mutations", "tracked_sites_observed", "lineages_with_signature_evidence"])}

  <h2>Gene Summary</h2>
  {html_table(gene_summary_rows, ["gene", "passing_mutations", "signature_mutations", "sample_count"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="annotated_mutations.tsv">annotated_mutations.tsv</a></li>
    <li><a href="annotated_allele_observations.tsv">annotated_allele_observations.tsv</a></li>
    <li><a href="annotated_tracked_mutations.tsv">annotated_tracked_mutations.tsv</a></li>
    <li><a href="signature_mutation_observations.tsv">signature_mutation_observations.tsv</a></li>
    <li><a href="mutation_alt_fraction_matrix.tsv">mutation_alt_fraction_matrix.tsv</a></li>
    <li><a href="mutation_summary_by_sample.tsv">mutation_summary_by_sample.tsv</a></li>
    <li><a href="mutation_summary_by_gene.tsv">mutation_summary_by_gene.tsv</a></li>
    <li><a href="mutation_annotation_issues.csv">mutation_annotation_issues.csv</a></li>
    <li><a href="annotate_and_parse_mutations_summary.json">annotate_and_parse_mutations_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 mutation annotation complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Passing annotated mutations: {len(annotated_variants)}")
print(f"Signature observation rows: {len(signature_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 mutation annotation failed. See {ISSUES_CSV}")