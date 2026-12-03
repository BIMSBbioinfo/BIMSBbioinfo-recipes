---
id: germline-vcf-annotation
cloud_id: 4wQl6bqvCYGfiCYH6o3S
name: Germline VCF Annotation
version: 1
type: user
---

# Germline VCF Annotation

## What this recipe does
This recipe's main aim is Germline VCF Annotation. Validates the germline VCF input bundle before annotation. It checks that the VCF, sample metadata, pedigree, phenotype table, reference genome, gene annotation, regulatory regions, population-frequency table, clinical-variant table, disease-gene table, and gene-panel table are present and internally consistent. It also verifies VCF sample/genotype structure, family/sample matching, PED consistency, HPO-like phenotype IDs, reference contig compatibility, and database headers. Prepares clean family, pedigree, proband, affected-status, sex, and phenotype metadata for germline variant interpretation. It merges sample metadata, PED relationships, and phenotype/HPO terms, infers candidate inheritance models per family, and writes standardized metadata tables for downstream inheritance and variant-prioritization nodes. Normalizes VCF records into stable CHROM:POS:REF:ALT variant IDs, splits multiallelic records into one row per ALT allele, remaps sample genotypes per split allele, and writes a clean variant table plus per-sample genotype calls for downstream consequence annotation and inheritance analysis. Collects the main outputs from the germline VCF annotation workflow and writes a final HTML index plus JSON/TSV manifests. The report links validation, metadata, normalization, consequence annotation, population/clinical annotation, inheritance inference, prioritization, gene-phenotype summaries, QC outputs, and plots.

## Steps
1. Data Input
   Collects a germline multi-sample VCF, family/sample metadata, pedigree structure, phenotype terms, reference genome, gene annotation, and local annotation databases. These inputs support variant validation, consequence annotation, population-frequency and clinical-database matching, inheritance-model analysis, phenotype-aware prioritization, QC summaries, and final reporting.
2. Validate Germline VCF Inputs
   Validates the germline VCF input bundle before annotation. It checks that the VCF, sample metadata, pedigree, phenotype table, reference genome, gene annotation, regulatory regions, population-frequency table, clinical-variant table, disease-gene table, and gene-panel table are present and internally consistent. It also verifies VCF sample/genotype structure, family/sample matching, PED consistency, HPO-like phenotype IDs, reference contig compatibility, and database headers.
   Code: `template_code/validate_germline_vcf_inputs.py`
3. Prepare Family and Phenotype Metadata
   Prepares clean family, pedigree, proband, affected-status, sex, and phenotype metadata for germline variant interpretation. It merges sample metadata, PED relationships, and phenotype/HPO terms, infers candidate inheritance models per family, and writes standardized metadata tables for downstream inheritance and variant-prioritization nodes.
   Code: `template_code/prepare_family_and_phenotype_metadata.py`
4. Normalize and Split Variants
   Normalizes VCF records into stable CHROM:POS:REF:ALT variant IDs, splits multiallelic records into one row per ALT allele, remaps sample genotypes per split allele, and writes a clean variant table plus per-sample genotype calls for downstream consequence annotation and inheritance analysis.
   Code: `template_code/normalize_and_split_variants.py`
5. Check Germline Annotation Resources
   Checks and summarizes the germline annotation resources used downstream: genome FASTA, gene annotation GTF, regulatory BED regions, population frequencies, clinical variant annotations, disease genes, and gene panels. It writes resource QC tables, gene/feature summaries, database summaries, a manifest, and an HTML report.
   Code: `template_code/check_germline_annotation_resources.py`
6. Annotate Variant Consequences
   Annotates each normalized germline variant with local gene/transcript context, feature overlap, regulatory-region overlap, nearest gene, consequence label, predicted impact class, and consequence severity rank. It combines the normalized variant table with the GTF and regulatory BED resources, producing a consequence-ready table for population/clinical annotation and inheritance prioritization.
   Code: `template_code/annotate_variant_consequences.py`
7. Add Population and Clinical Annotations
   Adds population-frequency, clinical-significance, disease-gene, inheritance-mode, and gene-panel annotations to the consequence-annotated germline variants. It matches variants by both canonical coordinates and original IDs, classifies rarity, summarizes clinical categories, and writes the enriched table used by inheritance and prioritization nodes.
   Code: `template_code/add_population_and_clinical_annotations.py`
8. Infer Inheritance and Zygosity
   Combines family metadata, genotype calls, and population/clinical annotated variants to infer per-sample zygosity and family-level inheritance evidence. It labels affected/unaffected carriers, de novo-compatible variants, dominant-like segregation, recessive homozygous candidates, possible compound-heterozygous genes, x-linked-like patterns, and assigns a segregation score for prioritization.
   Code: `template_code/infer_inheritance_and_zygosity.py`
9. Prioritize Germline Variants
   Ranks family-specific germline candidate variants using transparent component scores for clinical significance, predicted impact, rarity, inheritance segregation, gene-disease model match, gene validity, panel membership, phenotype/HPO overlap, and genotype quality. It assigns priority tiers, writes full and top-candidate tables, and produces an HTML report.
   Code: `template_code/prioritize_germline_variants.py`
10. Gene Phenotype Summary
   Aggregates prioritized germline candidates at gene, family-gene, and phenotype/HPO levels. It summarizes which genes are implicated per family, which HPO terms overlap disease-gene annotations, which panels/disease areas are represented, and which gene-phenotype pairs contain Tier 1 or Tier 2 candidates.
   Code: `template_code/gene_phenotype_summary.py`
11. Variant QC Summary
   Summarizes germline variant quality across variants, samples, and families. It reports filter status, variant types, Ti/Tv ratio, genotype missingness, carrier counts, mean depth, mean genotype quality, priority-tier distributions, impact/rarity summaries, and simple SVG QC plots.
   Code: `template_code/variant_qc_summary.py`
12. Plot Germline VCF Results
   Creates SVG summary plots for the germline VCF workflow: priority tiers, predicted impact, rarity classes, clinical categories, family candidate counts, chromosome distribution, top genes, top family-gene candidates, priority-score distribution, and depth-vs-genotype-quality QC. It also writes plot data tables and an HTML report.
   Code: `template_code/plot_germline_vcf_results.py`
13. Final Germline VCF Report Index
   Collects the main outputs from the germline VCF annotation workflow and writes a final HTML index plus JSON/TSV manifests. The report links validation, metadata, normalization, consequence annotation, population/clinical annotation, inheritance inference, prioritization, gene-phenotype summaries, QC outputs, and plots.
   Code: `template_code/final_germline_vcf_report_index.py`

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
