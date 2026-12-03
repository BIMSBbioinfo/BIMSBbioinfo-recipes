---
id: somatic-cancer-vcf-annotation
cloud_id: zXSd6s3mxMN3OMJO63CN
name: Somatic Cancer VCF Annotation
version: 1
type: user
---

# Somatic Cancer VCF Annotation

## What this recipe does
This recipe's main aim is Somatic Cancer VCF Annotation. Validates the somatic cancer VCF workflow inputs before annotation. It checks that the VCF, sample metadata, genome FASTA, gene annotation, population frequencies, cancer gene table, cancer variant annotations, target regions, and gene sets are present and readable; verifies VCF structure, sample matching, tumor/normal metadata, variant records, FILTER status, allele formats, and resource-table columns; then writes validation reports and input summaries for downstream somatic annotation nodes. Checks that all somatic cancer annotation resources are present, readable, and internally usable. It summarizes the genome FASTA, gene/transcript annotation, population-frequency table, cancer gene table, cancer variant evidence table, target regions, and cancer gene sets. It also writes cleaned resource tables and a manifest that downstream nodes can use for consequence annotation, cancer annotation, mutation burden summaries, prioritization, and final reporting. Normalizes the somatic VCF into a downstream-friendly variant table. It resolves the validated VCF path, splits multiallelic records into one row per ALT allele, minimally trims shared REF/ALT sequence, remaps genotype and allele-depth fields for each split allele, summarizes tumor and normal evidence, writes a normalized split VCF, and exports per-variant and per-sample evidence tables for cancer annotation and prioritization. Collects the main outputs from the somatic cancer VCF annotation workflow and writes a final HTML index plus JSON/TSV manifests. The report links validation, normalized variants, annotation resources, consequence/cancer annotations, tumor evidence, mutation burden, prioritized variants, gene/pathway summaries, QC tables, and plots.

## Steps
1. Data Input
   Collects the somatic variant call file, tumor/sample metadata, genome annotation resources, cancer annotation resources, and optional target-region/pathway files needed to annotate and prioritize cancer variants. The inputs are saved to input.json and used by downstream nodes to validate the VCF, normalize variants, annotate consequences, add cancer/population evidence, estimate tumor-level summaries, prioritize clinically or biologically relevant variants, and build the final report.
2. Validate Somatic VCF Inputs
   Validates the somatic cancer VCF workflow inputs before annotation. It checks that the VCF, sample metadata, genome FASTA, gene annotation, population frequencies, cancer gene table, cancer variant annotations, target regions, and gene sets are present and readable; verifies VCF structure, sample matching, tumor/normal metadata, variant records, FILTER status, allele formats, and resource-table columns; then writes validation reports and input summaries for downstream somatic annotation nodes.
   Code: `template_code/validate_somatic_vcf_inputs.py`
3. Check Somatic Annotation Resources
   Checks that all somatic cancer annotation resources are present, readable, and internally usable. It summarizes the genome FASTA, gene/transcript annotation, population-frequency table, cancer gene table, cancer variant evidence table, target regions, and cancer gene sets. It also writes cleaned resource tables and a manifest that downstream nodes can use for consequence annotation, cancer annotation, mutation burden summaries, prioritization, and final reporting.
   Code: `template_code/check_somatic_annotation_resources.py`
4. Normalize and Split Variants
   Normalizes the somatic VCF into a downstream-friendly variant table. It resolves the validated VCF path, splits multiallelic records into one row per ALT allele, minimally trims shared REF/ALT sequence, remaps genotype and allele-depth fields for each split allele, summarizes tumor and normal evidence, writes a normalized split VCF, and exports per-variant and per-sample evidence tables for cancer annotation and prioritization.
   Code: `template_code/normalize_and_split_variants.py`
5. Prepare Tumor Sample Metadata
   Cleans and standardizes the somatic cancer sample metadata after input validation. It verifies unique sample IDs, normalizes tumor/normal roles, checks patient-level tumor-normal pairing, validates optional purity and ploidy values, writes prepared tumor and normal metadata tables, and creates a tumor-normal pairing table for downstream tumor evidence annotation, QC, and prioritization.
   Code: `template_code/prepare_tumor_sample_metadata.py`
6. Annotate Variant Consequences
   Annotates each normalized somatic variant with gene, transcript, genomic feature, coding-context, consequence, and predicted impact. It reads the split variant table from normalize_and_split_variants, checks overlaps against the GTF annotation, marks variants inside target regions, assigns rule-based consequences such as missense-like, frameshift-like, in-frame indel, intronic, splice-region, or intergenic, and writes consequence tables and summaries for downstream cancer annotation and prioritization.
   Code: `template_code/annotate_variant_consequences.py`
7. Add Population and Cancer Annotations
   Adds population-frequency and cancer-specific annotations to each consequence-annotated somatic variant. It joins variants against the checked population-frequency table, cancer gene table, and cancer variant evidence table; flags common population variants, rare/absent variants, cancer genes, oncogenes, tumor suppressors, known or likely cancer driver annotations, actionability categories, and drug/evidence notes. It writes one enriched variant table plus match tables and summaries for downstream tumor evidence annotation and prioritization.
   Code: `template_code/add_population_and_cancer_annotations.py`
8. Annotate Tumor Evidence
   Combines cancer-annotated variants with tumor-normal sample evidence. It reads per-sample genotype, depth, alternate-depth, and allele-fraction values from the normalized VCF outputs, matches tumor samples to their paired normal samples, flags tumor VAF support, matched-normal contamination, non-PASS caller filters, population/artifact signals, and cancer-driver evidence, then writes tumor-level somatic evidence tables for mutation burden summaries and variant prioritization.
   Code: `template_code/annotate_tumor_evidence.py`
9. Mutation Burden and Spectrum Summary
   Computes per-sample somatic mutation burden and mutation-spectrum summaries from the high-confidence tumor variant evidence. It estimates mutation burden over the available target territory, summarizes SNV classes, Ti/Tv ratio, indel/SNV composition, optional trinucleotide contexts, and writes tables for downstream QC, plotting, and final reporting.
   Code: `template_code/mutation_burden_and_spectrum_summary.py`
10. Prioritize Somatic Cancer Variants
   Ranks somatic variants by tumor evidence, predicted consequence, cancer-gene relevance, population frequency, known cancer annotation, and actionability. It writes a prioritized tumor-variant table, top candidate variants, actionable variants, per-sample and per-gene summaries, and an HTML report for downstream pathway summaries, plots, and final reporting.
   Code: `template_code/prioritize_somatic_cancer_variants.py`
11. Somatic Variant QC Summary
   Summarizes somatic variant quality after tumor-evidence annotation. It reports VCF filter status, variant classes, tumor and normal allele fractions, depth support, high-confidence somatic calls, possible artifact flags, population-frequency flags, mutation burden summaries, and per-sample QC metrics. It writes tables and an HTML report for final review without removing variants.
   Code: `template_code/somatic_variant_qc_summary.py`
12. Cancer Gene and Pathway Summary
   Aggregates prioritized somatic variants at gene and pathway level. It summarizes recurrently affected cancer genes, candidate driver genes, actionable genes, affected tumor samples, and performs simple over-representation testing against the provided cancer gene sets. Outputs gene-level tables, pathway enrichment results, and an HTML report.
   Code: `template_code/cancer_gene_and_pathway_summary.py`
13. Plot Somatic VCF Results
   Creates visual summaries for the somatic VCF annotation workflow, including mutation burden, variant classes, substitution spectrum, priority tiers, top candidate cancer genes, pathway enrichment, and tumor allele-fraction/depth distributions. It writes SVG plots, a plot manifest, and an HTML plot index for the final report.
   Code: `template_code/plot_somatic_vcf_results.py`
14. Final Somatic Cancer VCF Report Index
   Collects the main outputs from the somatic cancer VCF annotation workflow and writes a final HTML index plus JSON/TSV manifests. The report links validation, normalized variants, annotation resources, consequence/cancer annotations, tumor evidence, mutation burden, prioritized variants, gene/pathway summaries, QC tables, and plots.
   Code: `template_code/final_somatic_cancer_vcf_report_index.py`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.

## Maintainers & Attribution
* **Created by:** Dr. Francesco Santini (Max Delbrück Center, Berlin)
* **Maintained by:** Akalin Lab team
