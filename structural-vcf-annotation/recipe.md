---
id: structural-vcf-annotation
cloud_id: d7rJbS86lDIk36jOjXMn
name: Structural VCF Annotation
version: 1
type: user
---

# Structural VCF Annotation

## What this recipe does
This recipe's main aim is Structural VCF Annotation. Validates the structural-variant workflow inputs before annotation. It checks that the SV VCF, sample metadata, reference genome, gene annotation, cytobands, repeat/segmental-duplication resources, known-SV table, disease-gene table, and gene sets exist and are readable. It verifies VCF structure, sample matching, SVTYPE/END/SVLEN fields, breakend mate consistency, genotype/support fields, contig compatibility, and writes validation reports and input summaries for downstream structural-variant annotation nodes. Checks and standardizes the reference/resource files used for structural-variant annotation. It summarizes the genome FASTA, parses gene/transcript/exon annotation, cleans cytoband, repeat-region, segmental-duplication, known-SV, disease-gene, and gene-set resources, and writes normalized resource tables for downstream SV genomic-context annotation, prioritization, pathway summaries, and reporting. Parses the structural-variant VCF into workflow-ready tables. It normalizes event coordinates, extracts SVTYPE, END, SVLEN, precision, caller, breakpoint and mate-breakend fields, classifies each event by SV class and size class, summarizes breakend pairs, and writes per-sample genotype/support evidence for downstream genomic-context annotation, QC, burden summaries, and prioritization. Collects the main outputs from the structural VCF annotation workflow and writes a final HTML report index plus JSON/TSV manifests. The index links validation, normalized SVs, genomic annotations, known/disease annotations, inferred effects, burden summaries, QC tables, prioritized candidates, gene/pathway summaries, and plots.

## Steps
1. Data Input
   Collects a structural-variant VCF, sample metadata, genome annotation, cytoband/repeat/context resources, known structural-variant annotations, disease-gene annotations, and pathway gene sets. These inputs are saved to input.json and used downstream to validate, classify, annotate, prioritize, summarize, and report structural variants.
2. Validate Structural VCF Inputs
   Validates the structural-variant workflow inputs before annotation. It checks that the SV VCF, sample metadata, reference genome, gene annotation, cytobands, repeat/segmental-duplication resources, known-SV table, disease-gene table, and gene sets exist and are readable. It verifies VCF structure, sample matching, SVTYPE/END/SVLEN fields, breakend mate consistency, genotype/support fields, contig compatibility, and writes validation reports and input summaries for downstream structural-variant annotation nodes.
   Code: `template_code/validate_structural_vcf_inputs.py`
3. Check Structural Annotation Resources
   Checks and standardizes the reference/resource files used for structural-variant annotation. It summarizes the genome FASTA, parses gene/transcript/exon annotation, cleans cytoband, repeat-region, segmental-duplication, known-SV, disease-gene, and gene-set resources, and writes normalized resource tables for downstream SV genomic-context annotation, prioritization, pathway summaries, and reporting.
   Code: `template_code/check_structural_annotation_resources.py`
4. Normalize and Classify SVs
   Parses the structural-variant VCF into workflow-ready tables. It normalizes event coordinates, extracts SVTYPE, END, SVLEN, precision, caller, breakpoint and mate-breakend fields, classifies each event by SV class and size class, summarizes breakend pairs, and writes per-sample genotype/support evidence for downstream genomic-context annotation, QC, burden summaries, and prioritization.
   Code: `template_code/normalize_and_classify_svs.py`
5. Prepare Sample Metadata
   Standardizes the sample metadata for the structural-variant annotation workflow. It reads the input sample table, validates sample identifiers, preserves phenotype/tissue/platform fields, assigns broad analysis groups such as affected, unaffected, tumor, normal, or control, checks consistency with VCF sample summaries when available, and writes cleaned metadata tables for downstream SV annotation, burden summaries, prioritization, and reporting.
   Code: `template_code/prepare_sample_metadata.py`
6. Annotate SV Genomic Context
   Annotates each normalized structural variant with genomic context. It reports gene overlaps, nearby breakpoint genes, cytoband locations, repeat-region overlaps, segmental-duplication overlaps, and broad predicted structural effects such as gene deletion, duplication, intragenic inversion, insertion within/near a gene, or breakend/fusion candidate context.
   Code: `template_code/annotate_sv_genomic_context.py`
7. Add Known SV and Disease Gene Annotations
   Adds known structural-variant and disease-gene annotations to each context-annotated SV. It matches SVs against known SV records by SV type, coordinates, breakpoint proximity, and affected genes, then flags variants affecting disease-associated genes. The node writes an enriched SV table plus match summaries for downstream dosage/fusion inference and prioritization.
   Code: `template_code/add_known_sv_and_disease_gene_annotations.py`
8. Infer Dosage and Fusion Effects
   Infers likely biological effects of structural variants from SV type, gene overlap, breakpoint context, known-SV matches, disease-gene annotations, and per-sample genotype support. It classifies variants as dosage-loss, copy-gain, gene-disruption, insertional, inversion, or fusion candidates, and writes focused tables for downstream burden summaries, prioritization, and reporting.
   Code: `template_code/infer_dosage_and_fusion_effects.py`
9. SV Burden and Class Summary
   Summarizes structural-variant burden across samples and variant classes. It counts carrier SVs per sample, breaks them down by SV type, broad SV class, size class, predicted effect, confidence, and disease/fusion/dosage flags, then writes cohort-level and per-sample tables for QC, prioritization, plots, and the final report.
   Code: `template_code/sv_burden_and_class_summary.py`
10. Structural Variant QC Summary
   Creates quality-control summaries for the structural-variant annotation workflow. It checks variant-level flags, filter status, SV class balance, sample carrier burden, genotype support, repeat/segmental-duplication context, and effect-confidence distribution. It writes QC tables and a compact HTML report for downstream plotting and final reporting.
   Code: `template_code/structural_variant_qc_summary.py`
11. Prioritize Structural Variants
   Prioritizes structural variants using predicted biological effect, known clinical/database annotations, disease-gene overlap, population frequency, carrier samples, and sample phenotype metadata. It produces a ranked SV table, a high-priority subset, candidate-gene summaries, and sample-level priority summaries for downstream plots and final reporting.
   Code: `template_code/prioritize_structural_variants.py`
12. Gene and Pathway Summary
   Summarizes candidate genes and pathways affected by prioritized structural variants. It links ranked SVs to candidate genes, disease-gene annotations, and pathway gene sets, then reports recurrently affected genes, high-priority genes, pathway memberships, and simple over-representation results for downstream plotting and final reporting.
   Code: `template_code/gene_and_pathway_summary.py`
13. Plot Structural VCF Results
   Creates visual summaries for the structural-variant annotation workflow. It plots SV type/class composition, size classes, predicted biological effects, per-sample SV burden, QC labels, priority classes, and top-ranked candidate variants. The outputs are dependency-free SVG figures plus an HTML plot index.
   Code: `template_code/plot_structural_vcf_results.py`
14. Final Structural VCF Report Index
   Collects the main outputs from the structural VCF annotation workflow and writes a final HTML report index plus JSON/TSV manifests. The index links validation, normalized SVs, genomic annotations, known/disease annotations, inferred effects, burden summaries, QC tables, prioritized candidates, gene/pathway summaries, and plots.
   Code: `template_code/final_structural_vcf_report_index.py`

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
