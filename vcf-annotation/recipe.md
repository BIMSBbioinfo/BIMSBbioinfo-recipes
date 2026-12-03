---
id: vcf-annotation
cloud_id: Ah68INfzVuA5GxFI04KT
name: VCF Annotation
version: 1
type: user
---

# VCF Annotation

## What this recipe does
This recipe's main aim is VCF Annotation. Validates the VCF annotation input configuration and checks that the required VCF, genome FASTA, and gene annotation files exist and are readable. It verifies the VCF header, sample columns, variant records, REF/ALT fields, contigs, coordinates, optional sample metadata, optional known-variant table, optional priority-gene table, and optional regulatory BED file. It writes validation reports and a normalized input manifest for downstream VCF annotation nodes. Checks and standardizes the genome/reference resources used by the VCF annotation workflow. It reads the genome FASTA, gene annotation GTF, optional known-variant table, optional priority-gene table, and optional regulatory BED file from input.json; validates their structure; exports clean TSV resource tables; and writes a resource manifest for downstream normalization, consequence annotation, known-variant annotation, and prioritization nodes. Creates the canonical variant set used by downstream annotation nodes. It reads the validated VCF and reference FASTA, splits multiallelic records into one ALT allele per row, performs simple allele trimming for a normalized representation, checks REF alleles against the reference sequence, rewrites genotype/allele-depth fields where possible, and writes both a split VCF and an analysis-friendly TSV table. Collects the main outputs from the VCF annotation workflow and writes a final HTML report index plus a JSON output manifest. The index links to input validation reports, normalized/split variants, consequence annotations, known-variant annotations, final annotated tables, QC summaries, prioritized candidate variants, and all generated plots.

## Steps
1. Data Input
   Collects the VCF file, genome/reference annotation resources, optional known-variant databases, optional regulatory regions, optional sample metadata, and analysis parameters needed to annotate and summarize small variants. The inputs are saved as input.json and passed to downstream VCF validation, normalization, annotation, prioritization, plotting, and report-index nodes.
2. Validate VCF Inputs
   Validates the VCF annotation input configuration and checks that the required VCF, genome FASTA, and gene annotation files exist and are readable. It verifies the VCF header, sample columns, variant records, REF/ALT fields, contigs, coordinates, optional sample metadata, optional known-variant table, optional priority-gene table, and optional regulatory BED file. It writes validation reports and a normalized input manifest for downstream VCF annotation nodes.
   Code: `template_code/validate_vcf_inputs.py`
3. Check Annotation Resources
   Checks and standardizes the genome/reference resources used by the VCF annotation workflow. It reads the genome FASTA, gene annotation GTF, optional known-variant table, optional priority-gene table, and optional regulatory BED file from input.json; validates their structure; exports clean TSV resource tables; and writes a resource manifest for downstream normalization, consequence annotation, known-variant annotation, and prioritization nodes.
   Code: `template_code/check_annotation_resources.py`
4. Normalize and Split Variants
   Creates the canonical variant set used by downstream annotation nodes. It reads the validated VCF and reference FASTA, splits multiallelic records into one ALT allele per row, performs simple allele trimming for a normalized representation, checks REF alleles against the reference sequence, rewrites genotype/allele-depth fields where possible, and writes both a split VCF and an analysis-friendly TSV table.
   Code: `template_code/normalize_and_split_variants.py`
5. Annotate Variant Consequences
   Annotates each normalized split variant with broad genomic consequences using the local gene annotation resources. It overlaps variants with genes, transcripts, exons, CDS features, nearby upstream/downstream gene regions, and optional regulatory regions; assigns consequence classes such as coding_sequence_variant, frameshift_variant, exon_variant, intron_variant, upstream_gene_variant, downstream_gene_variant, regulatory_region_variant, and intergenic_variant; then writes both a long annotation table and a one-row-per-variant primary consequence table.
   Code: `template_code/annotate_variant_consequences.py`
6. Add Known Variant Annotations
   Adds external/known-variant information to the consequence-annotated variants. It joins each normalized variant to the cleaned known-variant table by chromosome, position, REF, and ALT; adds dbSNP-like IDs, clinical significance labels, population allele frequency, known-variant evidence notes, and priority-gene flags; then writes an enriched variant annotation table for downstream summary, prioritization, plotting, and reporting.
   Code: `template_code/add_known_variant_annotations.py`
7. Build Annotated Variant Table
   Builds the main analyst-facing annotated variant table. It combines consequence annotations, known-variant annotations, priority-gene flags, quality/genotype summaries, and derived interpretation fields into a clean one-row-per-variant table. It also writes compact high-impact, clinical, rare, and coding/regulatory subset tables for downstream QC, prioritization, plotting, and final reporting.
   Code: `template_code/build_annotated_variant_table.py`
8. Prioritize High-Impact Variants
   Prioritizes annotated variants for review by combining predicted impact, consequence severity, clinical significance, rarity, priority-gene membership, filter status, genotype support, and QC flags. It writes a ranked variant table, high-confidence candidate table, review-tier tables, and a concise prioritization summary for downstream plotting and final reporting.
   Code: `template_code/prioritize_high_impact_variants.py`
9. Variant QC Summary
   Summarizes the annotated VCF results for quality control and cohort-level interpretation. It computes counts by chromosome, variant class, filter status, impact, consequence, known-variant match, clinical significance, population-frequency category, priority-gene status, genotype pattern, depth, quality, and Ti/Tv ratio; then writes compact QC summary tables for plotting and final reporting.
   Code: `template_code/variant_qc_summary.py`
10. Plot VCF Annotations Results
   Creates publication/report-ready summary plots for the annotated VCF workflow. It visualizes variant counts by chromosome, variant class, consequence, impact, filter status, clinical significance, known-variant match, review tier, priority score, depth, quality, and Ti/Tv summary. It writes PNG figures plus a plot manifest for the final report index.
   Code: `template_code/plot_vcf_annotations_results.py`
11. Final VCF Annotation Report Index
   Collects the main outputs from the VCF annotation workflow and writes a final HTML report index plus a JSON output manifest. The index links to input validation reports, normalized/split variants, consequence annotations, known-variant annotations, final annotated tables, QC summaries, prioritized candidate variants, and all generated plots.
   Code: `template_code/final_vcf_annotation_report_index.py`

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
