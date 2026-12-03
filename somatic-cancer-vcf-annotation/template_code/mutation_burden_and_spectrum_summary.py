#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("mutation_burden_and_spectrum_summary")
OUTDIR.mkdir(parents=True, exist_ok=True)

EVIDENCE_PATH = Path("annotate_tumor_evidence/tumor_variant_evidence.tsv")
HIGH_CONFIDENCE_PATH = Path("annotate_tumor_evidence/high_confidence_somatic_variants.tsv")
NORMALIZED_VARIANTS_PATH = Path("normalize_and_split_variants/normalized_variants.tsv")
TARGET_REGIONS_PATH = Path("check_somatic_annotation_resources/target_regions.tsv")
TARGET_REGION_SUMMARY_PATH = Path("check_somatic_annotation_resources/target_region_summary.tsv")
PAIR_METADATA_PATH = Path("prepare_tumor_sample_metadata/tumor_normal_pairs.tsv")
INPUT_JSON = Path("input.json")

ISSUES_PATH = OUTDIR / "mutation_burden_spectrum_issues.csv"
TMB_PATH = OUTDIR / "tumor_mutation_burden.tsv"
SPECTRUM_PATH = OUTDIR / "mutation_spectrum_by_sample.tsv"
SUBSTITUTION_SUMMARY_PATH = OUTDIR / "substitution_class_summary.tsv"
CONTEXT_PATH = OUTDIR / "trinucleotide_context_summary.tsv"
VARIANT_TYPE_PATH = OUTDIR / "variant_type_by_sample.tsv"
TITV_PATH = OUTDIR / "titv_summary.tsv"
TARGET_TERRITORY_PATH = OUTDIR / "target_territory_summary.tsv"
SUMMARY_PATH = OUTDIR / "mutation_burden_spectrum_summary.tsv"
MANIFEST_PATH = OUTDIR / "mutation_burden_spectrum_manifest.json"
REPORT_PATH = OUTDIR / "report.html"

SAMPLE_ALIASES = ["tumor_sample", "sample", "sample_id", "tumor"]
PATIENT_ALIASES = ["patient_id", "case_id", "patient", "case"]
TUMOR_TYPE_ALIASES = ["tumor_type", "cancer_type", "diagnosis"]
CHROM_ALIASES = ["chrom", "chromosome", "#CHROM", "CHROM", "contig"]
POS_ALIASES = ["pos", "position", "POS", "start"]
REF_ALIASES = ["ref", "REF", "reference_allele"]
ALT_ALIASES = ["alt", "ALT", "alternate_allele"]
IMPACT_ALIASES = ["impact", "variant_impact", "predicted_impact"]
CONSEQUENCE_ALIASES = ["consequence", "variant_consequence", "effect"]
FILTER_ALIASES = ["filter", "FILTER", "vcf_filter"]
GENE_ALIASES = ["gene_name", "gene", "symbol", "gene_id"]
DRIVER_ALIASES = ["known_driver_candidate", "known_cancer_variant", "cancer_variant_match"]
ACTIONABILITY_ALIASES = ["actionability", "actionability_level", "therapeutic_context", "drug", "therapy"]
HIGH_CONF_ALIASES = ["high_confidence_somatic", "high_confidence", "is_high_confidence", "somatic_high_confidence"]
EVIDENCE_LEVEL_ALIASES = ["evidence_level", "somatic_evidence_level", "evidence_status"]

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
SIX_CLASSES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
VARIANT_TYPES = ["snv", "insertion", "deletion", "mnv", "complex", "symbolic"]


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []

        rows = []
        for row in reader:
            clean = {key: (value or "").strip() for key, value in row.items()}
            if any(value for value in clean.values()):
                rows.append(clean)

        return rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_issues(issues):
    fieldnames = ["level", "source", "item", "message"]
    with ISSUES_PATH.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for issue in issues:
            writer.writerow(issue)


def issue(level, source, item, message):
    return {
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    }


def pick(row, aliases, default=""):
    lower = {key.lower(): key for key in row.keys()}
    for alias in aliases:
        if alias in row and str(row[alias]).strip() != "":
            return str(row[alias]).strip()
        key = lower.get(alias.lower())
        if key is not None and str(row.get(key, "")).strip() != "":
            return str(row[key]).strip()
    return default


def to_int(value, default=None):
    try:
        if value in (None, ""):
            return default
        return int(float(str(value)))
    except Exception:
        return default


def to_float(value, default=None):
    try:
        if value in (None, ""):
            return default
        return float(str(value))
    except Exception:
        return default


def input_value(key, default=""):
    if not INPUT_JSON.exists():
        return default

    try:
        data = json.loads(INPUT_JSON.read_text(encoding="utf-8-sig"))
    except Exception:
        return default

    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default

    return value


def variant_key(row):
    chrom = pick(row, CHROM_ALIASES)
    pos = pick(row, POS_ALIASES)
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()

    direct = pick(row, ["variant_id", "variant_key", "normalized_variant_id"])
    if direct:
        return direct

    return f"{chrom}:{pos}:{ref}>{alt}"


def classify_variant(ref, alt):
    ref = (ref or "").upper()
    alt = (alt or "").upper()

    if not ref or not alt:
        return "complex"
    if alt.startswith("<") and alt.endswith(">"):
        return "symbolic"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnv"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"

    return "complex"


def normalized_substitution(ref, alt):
    ref = (ref or "").upper()
    alt = (alt or "").upper()

    if len(ref) != 1 or len(alt) != 1:
        return ""

    if ref not in "ACGT" or alt not in "ACGT":
        return ""

    if ref in ("A", "G"):
        ref = ref.translate(COMP).upper()
        alt = alt.translate(COMP).upper()

    return f"{ref}>{alt}"


def transition_status(ref, alt):
    ref = (ref or "").upper()
    alt = (alt or "").upper()

    if len(ref) != 1 or len(alt) != 1:
        return ""

    if {ref, alt} in ({"A", "G"}, {"C", "T"}):
        return "transition"

    if ref in "ACGT" and alt in "ACGT":
        return "transversion"

    return ""


def load_fasta_contexts(issues):
    genome_fasta = input_value("GENOME_FASTA", "input/reference/genome.fa")
    path = Path(genome_fasta)

    if not path.exists():
        issues.append(issue("WARNING", "GENOME_FASTA", str(path), "Genome FASTA not found; trinucleotide context will be unavailable"))
        return {}

    max_context_fasta_bytes = 100_000_000
    if path.stat().st_size > max_context_fasta_bytes:
        issues.append(issue("WARNING", "GENOME_FASTA", str(path), "Genome FASTA is large; trinucleotide context extraction skipped in this lightweight node"))
        return {}

    sequences = {}
    current = None
    chunks = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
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


def trinucleotide_context(row, sequences):
    if not sequences:
        return "NA"

    chrom = pick(row, CHROM_ALIASES)
    pos = to_int(pick(row, POS_ALIASES))
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()

    if chrom not in sequences or pos is None or len(ref) != 1 or len(alt) != 1:
        return "NA"

    seq = sequences[chrom]
    index = pos - 1

    if index <= 0 or index >= len(seq) - 1:
        return "NA"

    context = seq[index - 1:index + 2].upper()
    if len(context) != 3 or any(base not in "ACGT" for base in context):
        return "NA"

    if context[1] != ref:
        return "NA"

    if ref in ("A", "G"):
        context = context.translate(COMP)[::-1].upper()
        ref = ref.translate(COMP).upper()
        alt = alt.translate(COMP).upper()

    return f"{context[0]}[{ref}>{alt}]{context[2]}"


def is_truthy(value):
    return str(value).strip().lower() in {"1", "yes", "true", "pass", "passed", "high", "high_confidence"}


def is_high_confidence(row):
    for alias in HIGH_CONF_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    evidence = pick(row, EVIDENCE_LEVEL_ALIASES).lower()
    if evidence in {"high", "strong", "high_confidence", "pass"}:
        return True

    return False


def is_coding_or_splice(row):
    impact = pick(row, IMPACT_ALIASES).lower()
    consequence = pick(row, CONSEQUENCE_ALIASES).lower()

    if impact in {"high", "moderate"}:
        return True

    coding_terms = [
        "missense",
        "nonsense",
        "stop",
        "frameshift",
        "splice",
        "coding",
        "protein",
        "start_lost",
        "stop_lost",
    ]

    return any(term in consequence for term in coding_terms)


def is_high_impact(row):
    impact = pick(row, IMPACT_ALIASES).lower()
    consequence = pick(row, CONSEQUENCE_ALIASES).lower()

    if impact == "high":
        return True

    high_terms = ["frameshift", "stop_gained", "stop_lost", "start_lost", "splice_acceptor", "splice_donor"]
    return any(term in consequence for term in high_terms)


def is_known_driver(row):
    for alias in DRIVER_ALIASES:
        if is_truthy(pick(row, [alias])):
            return True

    role = pick(row, ["cancer_gene_role", "role", "oncogene_tsg"]).lower()
    if role and role not in {"na", "none", "unknown"}:
        return True

    return False


def is_actionable(row):
    for alias in ACTIONABILITY_ALIASES:
        value = pick(row, [alias]).strip().lower()
        if value and value not in {"na", "none", "unknown", "not_available", "not_actionable"}:
            return True

    return False


def load_sample_info(evidence_rows):
    sample_info = {}

    for row in read_tsv(PAIR_METADATA_PATH):
        tumor = pick(row, ["tumor_sample", "tumor", "sample"])
        if not tumor:
            continue

        sample_info[tumor] = {
            "tumor_sample": tumor,
            "patient_id": pick(row, PATIENT_ALIASES),
            "normal_sample": pick(row, ["normal_sample", "normal"]),
            "tumor_type": pick(row, TUMOR_TYPE_ALIASES),
        }

    for row in evidence_rows:
        tumor = pick(row, SAMPLE_ALIASES)
        if not tumor:
            continue

        sample_info.setdefault(tumor, {
            "tumor_sample": tumor,
            "patient_id": pick(row, PATIENT_ALIASES),
            "normal_sample": pick(row, ["normal_sample", "normal"]),
            "tumor_type": pick(row, TUMOR_TYPE_ALIASES),
        })

        if not sample_info[tumor].get("patient_id"):
            sample_info[tumor]["patient_id"] = pick(row, PATIENT_ALIASES)
        if not sample_info[tumor].get("tumor_type"):
            sample_info[tumor]["tumor_type"] = pick(row, TUMOR_TYPE_ALIASES)

    return sample_info


def load_target_territory(issues):
    target_rows = read_tsv(TARGET_REGIONS_PATH)
    total_bp = 0
    region_count = 0

    for row in target_rows:
        start = to_int(pick(row, ["start", "chromStart", "region_start", "start_0based"]))
        end = to_int(pick(row, ["end", "chromEnd", "region_end"]))

        if start is None or end is None:
            continue

        length = max(0, end - start)
        if length > 0:
            total_bp += length
            region_count += 1

    if total_bp > 0:
        return total_bp, region_count, str(TARGET_REGIONS_PATH)

    summary_rows = read_tsv(TARGET_REGION_SUMMARY_PATH)
    for row in summary_rows:
        metric = pick(row, ["metric", "name"]).lower()
        value = to_int(pick(row, ["value", "count", "total_bp"]))

        if value is not None and metric in {"total_bp", "target_bp", "target_bases", "total_target_bp"}:
            return value, region_count, str(TARGET_REGION_SUMMARY_PATH)

    issues.append(issue("WARNING", "TARGET_REGIONS", str(TARGET_REGIONS_PATH), "Target territory unavailable; mutation burden per Mb will be reported as NA"))
    return 0, 0, ""


def deduplicate_rows(rows):
    seen = set()
    deduped = []

    for row in rows:
        sample = pick(row, SAMPLE_ALIASES)
        key = (sample, variant_key(row))

        if not sample:
            continue

        if key in seen:
            continue

        seen.add(key)
        deduped.append(row)

    return deduped


issues = []

if not EVIDENCE_PATH.exists():
    issues.append(issue("ERROR", "INPUT", str(EVIDENCE_PATH), "Tumor evidence table does not exist"))

evidence_rows = read_tsv(EVIDENCE_PATH)
if not evidence_rows:
    issues.append(issue("ERROR", "INPUT", str(EVIDENCE_PATH), "Tumor evidence table contains no rows"))

if issues and any(row["level"] == "ERROR" for row in issues):
    write_issues(issues)
    raise SystemExit("Mutation burden and spectrum summary cannot run. See " + str(ISSUES_PATH))

high_confidence_rows = read_tsv(HIGH_CONFIDENCE_PATH)

if high_confidence_rows:
    burden_rows = deduplicate_rows(high_confidence_rows)
    burden_source = str(HIGH_CONFIDENCE_PATH)
else:
    burden_rows = deduplicate_rows([row for row in evidence_rows if is_high_confidence(row)])
    burden_source = str(EVIDENCE_PATH)

    if not burden_rows:
        issues.append(issue("WARNING", "SOMATIC_EVIDENCE", str(EVIDENCE_PATH), "No high-confidence somatic variants found; burden counts will be zero"))

normalized_rows = read_tsv(NORMALIZED_VARIANTS_PATH)
if not normalized_rows:
    issues.append(issue("WARNING", "NORMALIZED_VARIANTS", str(NORMALIZED_VARIANTS_PATH), "Normalized variant table not found or empty"))

sample_info = load_sample_info(evidence_rows)
sample_order = sorted(sample_info)

for row in burden_rows:
    sample = pick(row, SAMPLE_ALIASES)
    if sample and sample not in sample_info:
        sample_info[sample] = {
            "tumor_sample": sample,
            "patient_id": pick(row, PATIENT_ALIASES),
            "normal_sample": pick(row, ["normal_sample", "normal"]),
            "tumor_type": pick(row, TUMOR_TYPE_ALIASES),
        }
        sample_order.append(sample)

sample_order = sorted(set(sample_order))

target_bp, target_region_count, target_source = load_target_territory(issues)
target_mb = target_bp / 1_000_000 if target_bp > 0 else None

sequences = load_fasta_contexts(issues)

variant_records = []

for row in burden_rows:
    sample = pick(row, SAMPLE_ALIASES)
    chrom = pick(row, CHROM_ALIASES)
    pos = pick(row, POS_ALIASES)
    ref = pick(row, REF_ALIASES).upper()
    alt = pick(row, ALT_ALIASES).upper()

    if not sample:
        continue

    vtype = classify_variant(ref, alt)
    sub_class = normalized_substitution(ref, alt) if vtype == "snv" else ""
    titv = transition_status(ref, alt) if vtype == "snv" else ""
    context = trinucleotide_context(row, sequences) if vtype == "snv" else "NA"

    variant_records.append({
        "tumor_sample": sample,
        "patient_id": sample_info.get(sample, {}).get("patient_id", pick(row, PATIENT_ALIASES)),
        "tumor_type": sample_info.get(sample, {}).get("tumor_type", pick(row, TUMOR_TYPE_ALIASES)),
        "variant_id": variant_key(row),
        "chrom": chrom,
        "pos": pos,
        "ref": ref,
        "alt": alt,
        "gene": pick(row, GENE_ALIASES),
        "filter": pick(row, FILTER_ALIASES),
        "consequence": pick(row, CONSEQUENCE_ALIASES),
        "impact": pick(row, IMPACT_ALIASES),
        "variant_type": vtype,
        "substitution_class": sub_class,
        "trinucleotide_context": context,
        "titv_class": titv,
        "coding_or_splice": "yes" if is_coding_or_splice(row) else "no",
        "high_impact": "yes" if is_high_impact(row) else "no",
        "known_driver_candidate": "yes" if is_known_driver(row) else "no",
        "actionable": "yes" if is_actionable(row) else "no",
    })

by_sample_type = defaultdict(Counter)
by_sample_substitution = defaultdict(Counter)
by_sample_context = defaultdict(Counter)
by_sample_titv = defaultdict(Counter)
sample_gene_set = defaultdict(set)
sample_variant_ids = defaultdict(set)

for record in variant_records:
    sample = record["tumor_sample"]
    sample_variant_ids[sample].add(record["variant_id"])

    by_sample_type[sample][record["variant_type"]] += 1

    if record["substitution_class"]:
        by_sample_substitution[sample][record["substitution_class"]] += 1

    if record["trinucleotide_context"] != "NA":
        by_sample_context[sample][record["trinucleotide_context"]] += 1

    if record["titv_class"]:
        by_sample_titv[sample][record["titv_class"]] += 1

    if record["gene"]:
        sample_gene_set[sample].add(record["gene"])

burden_rows_out = []

for sample in sample_order:
    sample_records = [record for record in variant_records if record["tumor_sample"] == sample]

    total_variants = len(sample_variant_ids[sample])
    snvs = sum(1 for record in sample_records if record["variant_type"] == "snv")
    indels = sum(1 for record in sample_records if record["variant_type"] in {"insertion", "deletion"})
    coding_or_splice = sum(1 for record in sample_records if record["coding_or_splice"] == "yes")
    high_impact = sum(1 for record in sample_records if record["high_impact"] == "yes")
    known_driver = sum(1 for record in sample_records if record["known_driver_candidate"] == "yes")
    actionable = sum(1 for record in sample_records if record["actionable"] == "yes")

    tmb = ""
    if target_mb is not None and target_mb > 0:
        tmb = total_variants / target_mb

    burden_rows_out.append({
        "tumor_sample": sample,
        "patient_id": sample_info.get(sample, {}).get("patient_id", ""),
        "normal_sample": sample_info.get(sample, {}).get("normal_sample", ""),
        "tumor_type": sample_info.get(sample, {}).get("tumor_type", ""),
        "high_confidence_variants": total_variants,
        "high_confidence_snvs": snvs,
        "high_confidence_indels": indels,
        "coding_or_splice_variants": coding_or_splice,
        "high_impact_variants": high_impact,
        "known_driver_candidate_variants": known_driver,
        "actionable_variants": actionable,
        "mutated_genes": len(sample_gene_set[sample]),
        "target_territory_bp": target_bp if target_bp > 0 else "",
        "target_territory_mb": f"{target_mb:.6f}" if target_mb is not None else "",
        "tmb_variants_per_mb": f"{tmb:.6f}" if tmb != "" else "",
    })

write_tsv(
    TMB_PATH,
    burden_rows_out,
    [
        "tumor_sample",
        "patient_id",
        "normal_sample",
        "tumor_type",
        "high_confidence_variants",
        "high_confidence_snvs",
        "high_confidence_indels",
        "coding_or_splice_variants",
        "high_impact_variants",
        "known_driver_candidate_variants",
        "actionable_variants",
        "mutated_genes",
        "target_territory_bp",
        "target_territory_mb",
        "tmb_variants_per_mb",
    ],
)

spectrum_rows = []

for sample in sample_order:
    total_snvs = sum(by_sample_substitution[sample].values())

    for sub_class in SIX_CLASSES:
        count = by_sample_substitution[sample][sub_class]
        fraction = count / total_snvs if total_snvs > 0 else 0

        spectrum_rows.append({
            "tumor_sample": sample,
            "substitution_class": sub_class,
            "count": count,
            "fraction_of_sample_snvs": f"{fraction:.6f}",
        })

write_tsv(
    SPECTRUM_PATH,
    spectrum_rows,
    ["tumor_sample", "substitution_class", "count", "fraction_of_sample_snvs"],
)

substitution_summary = []
all_substitution_counts = Counter()

for sample_counts in by_sample_substitution.values():
    all_substitution_counts.update(sample_counts)

total_all_snvs = sum(all_substitution_counts.values())

for sub_class in SIX_CLASSES:
    count = all_substitution_counts[sub_class]
    fraction = count / total_all_snvs if total_all_snvs > 0 else 0

    substitution_summary.append({
        "substitution_class": sub_class,
        "count": count,
        "fraction_of_all_snvs": f"{fraction:.6f}",
    })

write_tsv(
    SUBSTITUTION_SUMMARY_PATH,
    substitution_summary,
    ["substitution_class", "count", "fraction_of_all_snvs"],
)

context_counts = Counter()
for sample_counts in by_sample_context.values():
    context_counts.update(sample_counts)

context_rows = [
    {
        "trinucleotide_context": context,
        "count": count,
    }
    for context, count in sorted(context_counts.items(), key=lambda item: (-item[1], item[0]))
]

write_tsv(CONTEXT_PATH, context_rows, ["trinucleotide_context", "count"])

variant_type_rows = []

for sample in sample_order:
    total = sum(by_sample_type[sample].values())

    for variant_type in VARIANT_TYPES:
        count = by_sample_type[sample][variant_type]
        fraction = count / total if total > 0 else 0

        variant_type_rows.append({
            "tumor_sample": sample,
            "variant_type": variant_type,
            "count": count,
            "fraction_of_sample_variants": f"{fraction:.6f}",
        })

write_tsv(
    VARIANT_TYPE_PATH,
    variant_type_rows,
    ["tumor_sample", "variant_type", "count", "fraction_of_sample_variants"],
)

titv_rows = []

for sample in sample_order:
    transitions = by_sample_titv[sample]["transition"]
    transversions = by_sample_titv[sample]["transversion"]

    if transversions > 0:
        ratio = transitions / transversions
        ratio_text = f"{ratio:.6f}"
    else:
        ratio_text = "NA"

    titv_rows.append({
        "tumor_sample": sample,
        "transitions": transitions,
        "transversions": transversions,
        "titv_ratio": ratio_text,
    })

write_tsv(TITV_PATH, titv_rows, ["tumor_sample", "transitions", "transversions", "titv_ratio"])

target_rows = [
    {"metric": "target_region_source", "value": target_source},
    {"metric": "target_region_count", "value": target_region_count},
    {"metric": "target_territory_bp", "value": target_bp if target_bp > 0 else "NA"},
    {"metric": "target_territory_mb", "value": f"{target_mb:.6f}" if target_mb is not None else "NA"},
]

write_tsv(TARGET_TERRITORY_PATH, target_rows, ["metric", "value"])

status = "PASS"
if any(row["level"] == "WARNING" for row in issues):
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "tumor_samples", "value": len(sample_order)},
    {"metric": "evidence_rows", "value": len(evidence_rows)},
    {"metric": "burden_source", "value": burden_source},
    {"metric": "high_confidence_variants_used", "value": len(variant_records)},
    {"metric": "normalized_variant_rows", "value": len(normalized_rows)},
    {"metric": "total_snvs", "value": total_all_snvs},
    {"metric": "total_indels", "value": sum(1 for record in variant_records if record["variant_type"] in {"insertion", "deletion"})},
    {"metric": "total_known_driver_candidates", "value": sum(1 for record in variant_records if record["known_driver_candidate"] == "yes")},
    {"metric": "total_actionable_variants", "value": sum(1 for record in variant_records if record["actionable"] == "yes")},
    {"metric": "target_territory_bp", "value": target_bp if target_bp > 0 else "NA"},
]

write_tsv(SUMMARY_PATH, summary_rows, ["metric", "value"])
write_issues(issues)

manifest = {
    "status": status,
    "inputs": {
        "tumor_evidence": str(EVIDENCE_PATH),
        "high_confidence_somatic_variants": str(HIGH_CONFIDENCE_PATH),
        "normalized_variants": str(NORMALIZED_VARIANTS_PATH),
        "target_regions": str(TARGET_REGIONS_PATH),
    },
    "outputs": {
        "tumor_mutation_burden": str(TMB_PATH),
        "mutation_spectrum_by_sample": str(SPECTRUM_PATH),
        "substitution_class_summary": str(SUBSTITUTION_SUMMARY_PATH),
        "trinucleotide_context_summary": str(CONTEXT_PATH),
        "variant_type_by_sample": str(VARIANT_TYPE_PATH),
        "titv_summary": str(TITV_PATH),
        "target_territory_summary": str(TARGET_TERRITORY_PATH),
        "summary": str(SUMMARY_PATH),
        "issues": str(ISSUES_PATH),
        "report": str(REPORT_PATH),
    },
}

MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

rows_html = []
for row in burden_rows_out:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['tumor_sample']))}</td>"
        f"<td>{html.escape(str(row['patient_id']))}</td>"
        f"<td>{html.escape(str(row['tumor_type']))}</td>"
        f"<td>{html.escape(str(row['high_confidence_variants']))}</td>"
        f"<td>{html.escape(str(row['high_confidence_snvs']))}</td>"
        f"<td>{html.escape(str(row['high_confidence_indels']))}</td>"
        f"<td>{html.escape(str(row['known_driver_candidate_variants']))}</td>"
        f"<td>{html.escape(str(row['actionable_variants']))}</td>"
        f"<td>{html.escape(str(row['tmb_variants_per_mb']))}</td>"
        "</tr>"
    )

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Mutation burden and spectrum summary</title>
</head>
<body>
  <h1>Mutation burden and spectrum summary</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Per-sample mutation burden</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr>
        <th>Tumor sample</th>
        <th>Patient</th>
        <th>Tumor type</th>
        <th>Variants</th>
        <th>SNVs</th>
        <th>Indels</th>
        <th>Known driver candidates</th>
        <th>Actionable variants</th>
        <th>TMB variants/Mb</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="tumor_mutation_burden.tsv">tumor_mutation_burden.tsv</a></li>
    <li><a href="mutation_spectrum_by_sample.tsv">mutation_spectrum_by_sample.tsv</a></li>
    <li><a href="substitution_class_summary.tsv">substitution_class_summary.tsv</a></li>
    <li><a href="trinucleotide_context_summary.tsv">trinucleotide_context_summary.tsv</a></li>
    <li><a href="variant_type_by_sample.tsv">variant_type_by_sample.tsv</a></li>
    <li><a href="titv_summary.tsv">titv_summary.tsv</a></li>
    <li><a href="target_territory_summary.tsv">target_territory_summary.tsv</a></li>
    <li><a href="mutation_burden_spectrum_summary.tsv">mutation_burden_spectrum_summary.tsv</a></li>
    <li><a href="mutation_burden_spectrum_issues.csv">mutation_burden_spectrum_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT_PATH.write_text(report, encoding="utf-8")

print("Mutation burden and spectrum summary complete.")
print(f"Status: {status}")
print(f"Tumor samples: {len(sample_order)}")
print(f"High-confidence variants used: {len(variant_records)}")
print(f"Outputs written to: {OUTDIR}")