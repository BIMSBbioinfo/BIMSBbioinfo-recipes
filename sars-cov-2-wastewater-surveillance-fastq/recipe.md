---
id: sars-cov-2-wastewater-surveillance-fastq
cloud_id: fdq0FbhHRgKftNQqi8bF
name: SARS-CoV-2 Wastewater Surveillance FASTQ
version: 1
type: user
---

# SARS-CoV-2 Wastewater Surveillance FASTQ

## What this recipe does
This recipe's main aim is SARS-CoV-2 Wastewater Surveillance FASTQ. Validates the SARS-CoV-2 wastewater surveillance workflow inputs. It checks that the sample sheet, paired-end FASTQ directory, SARS-CoV-2 reference FASTA, genome annotation, ARTIC primer BED, tracked mutation BED, signature mutation table, lineage definition table, and taxonomy marker FASTA exist and are internally consistent. It writes resolved input paths, validation issues, sample/read summaries, and reference-resource summaries for downstream nodes. Inspects paired-end SARS-CoV-2 FASTQ files before trimming and alignment. It checks FASTQ record structure, read counts, read-length distributions, base-quality summaries, GC/N content, R1/R2 pairing consistency, and common adapter/poly-base signals. It writes per-file and per-sample QC tables plus an HTML summary for downstream trimming and reporting. Checks and standardizes the SARS-CoV-2 reference resources used by the workflow. It validates the reference FASTA, genome annotation GFF3, ARTIC primer BED, tracked mutation BED, lineage signature mutation table, lineage definition table, and taxonomy marker FASTA. It writes cleaned resource manifests and QC summaries for genome indexing, primer trimming, coverage QC, mutation annotation, lineage summarization, and unaligned-read classification. Collects the main outputs from the SARS-CoV-2 wastewater surveillance workflow and writes a final HTML index plus JSON/TSV manifests. The report links to validation, FASTQ QC, trimming, alignment, coverage, taxonomy, mutation, lineage, and surveillance overview outputs, and flags missing expected files without recomputing analysis.

## Steps
1. Data Input
   Collects paired-end SARS-CoV-2 wastewater sequencing reads, sample/date/location metadata, SARS-CoV-2 reference resources, ARTIC primer coordinates, tracked mutation loci, lineage signature definitions, and marker sequences for unaligned-read classification. These inputs are saved to input.json and used by downstream nodes for QC, alignment, mutation calling, lineage surveillance, taxonomy summaries, and final reporting.
2. Validate SARS-CoV-2 Inputs
   Validates the SARS-CoV-2 wastewater surveillance workflow inputs. It checks that the sample sheet, paired-end FASTQ directory, SARS-CoV-2 reference FASTA, genome annotation, ARTIC primer BED, tracked mutation BED, signature mutation table, lineage definition table, and taxonomy marker FASTA exist and are internally consistent. It writes resolved input paths, validation issues, sample/read summaries, and reference-resource summaries for downstream nodes.
   Code: `template_code/validate_sars_cov_2_inputs.py`
3. Inspect FASTQ Files
   Inspects paired-end SARS-CoV-2 FASTQ files before trimming and alignment. It checks FASTQ record structure, read counts, read-length distributions, base-quality summaries, GC/N content, R1/R2 pairing consistency, and common adapter/poly-base signals. It writes per-file and per-sample QC tables plus an HTML summary for downstream trimming and reporting.
   Code: `template_code/inspect_fastq_files.py`
4. Check SARS-CoV-2 Reference Resources
   Checks and standardizes the SARS-CoV-2 reference resources used by the workflow. It validates the reference FASTA, genome annotation GFF3, ARTIC primer BED, tracked mutation BED, lineage signature mutation table, lineage definition table, and taxonomy marker FASTA. It writes cleaned resource manifests and QC summaries for genome indexing, primer trimming, coverage QC, mutation annotation, lineage summarization, and unaligned-read classification.
   Code: `template_code/check_sars_cov_2_reference_resources.py`
5. Prepare Sample Metadata
   Prepares SARS-CoV-2 wastewater sample metadata for downstream surveillance analysis. It reads the validated sample sheet, standardizes sample names, paired FASTQ paths, collection dates, locations, coordinates, and run-order fields, then writes clean sample metadata tables and location/time summaries for QC, mutation, lineage, and final overview nodes.
   Code: `template_code/prepare_sample_metadata.py`
6. Trim Reads
   Trims and filters paired-end SARS-CoV-2 FASTQ reads with fastp. It uses the inspected FASTQ sample list, removes adapter/poly-base artifacts, applies quality and minimum-length filtering, writes trimmed paired FASTQ files, preserves per-sample fastp JSON/HTML reports, and records a trimmed-read manifest for SARS-CoV-2 reference alignment.
   Code: `template_code/trim_reads.py`
7. Build BWA Reference Index
   Builds a BWA alignment index for the checked SARS-CoV-2 reference genome. It copies the reference FASTA into the node output folder, runs bwa index, creates a FASTA index with samtools faidx, verifies all expected index files, and writes a manifest for downstream SARS-CoV-2 read alignment, coverage QC, and variant calling.
   Code: `template_code/build_bwa_reference_index.py`
8. Align Reads to SARS-CoV-2 Reference
   Aligns trimmed paired-end reads to the indexed SARS-CoV-2 reference genome using bwa mem. It converts alignments to coordinate-sorted BAM files with samtools, creates BAM indexes, records per-sample alignment logs and flagstat summaries, and writes BAM manifests for downstream filtering, primer trimming, coverage QC, and variant calling.
   Code: `template_code/align_reads_to_sars_cov_2_reference.py`
9. Filter Aligned and Unaligned Reads
   Splits aligned SARS-CoV-2 BAM files into mapped reads retained for primer trimming, coverage QC, and variant calling, and unmapped reads retained for the later taxonomy branch. It filters primary mapped alignments, sorts and indexes filtered BAMs, exports unmapped reads to FASTQ, writes samtools QC summaries, and records manifests for downstream nodes.
   Code: `template_code/filter_aligned_and_unaligned_reads.py`
10. Trim ARTIC Primers
   Removes ARTIC primer-overlap sequence from mapped SARS-CoV-2 BAM files using ivar trim. It reads the filtered mapped BAM manifest and checked primer BED resource, creates primer-trimmed sorted/indexed BAM files, writes per-sample trimming logs and flagstat summaries, and records a BAM manifest for downstream coverage QC and variant calling.
   Code: `template_code/trim_artic_primers.py`
11. Classify Unaligned Reads
   Classifies reads that did not align to the SARS-CoV-2 reference using a lightweight marker-based approach. It reads the unaligned FASTQ manifest, compares unaligned reads against the configured taxonomy marker FASTA using k-mer evidence, assigns reads to the best-supported marker/taxon when possible, and writes per-sample taxonomy counts, marker evidence tables, and an HTML summary for the downstream taxonomy report.
   Code: `template_code/classify_unaligned_reads.py`
12. Call SARS-CoV-2 Variants
   Calls SARS-CoV-2 nucleotide variants from primer-trimmed BAM files using samtools mpileup. It estimates per-sample allele counts and allele frequencies, reports passing SNV calls, records all observed non-reference alleles, explicitly summarizes tracked/signature mutation sites, and writes manifests for downstream mutation annotation and lineage-summary nodes.
   Code: `template_code/call_sars_cov_2_variants.py`
13. Alignment and Coverage QC
   Computes alignment and genome-coverage QC from primer-trimmed SARS-CoV-2 BAM files. It summarizes mapped reads, genome-wide depth, coverage breadth at common thresholds, low-coverage regions, coverage over tracked mutation sites, and coverage over annotated viral genes. It writes QC tables, per-sample depth files, SVG coverage plots, and a manifest for downstream variant calling and sample QC reporting.
   Code: `template_code/alignment_and_coverage_qc.py`
14. Taxonomy Report
   Builds a consolidated taxonomy report for reads that did not align to the SARS-CoV-2 reference. It summarizes classified, ambiguous, and unclassified unaligned reads per sample, combines taxonomy counts with sample date/location metadata when available, identifies top marker-supported taxa, creates simple SVG summary plots, and writes an HTML report plus machine-readable output tables.
   Code: `template_code/taxonomy_report.py`
15. Annotate and Parse Mutations
   Annotates SARS-CoV-2 mutation calls with genomic context, viral gene/CDS overlap, predicted coding consequence when possible, tracked mutation status, and lineage-signature metadata. It parses nucleotide mutation IDs, summarizes observed and passing mutations per sample/gene, builds mutation presence matrices, and writes clean tables for downstream lineage summaries and variant reports.
   Code: `template_code/annotate_and_parse_mutations.py`
16. Sample QC Report
   Builds a per-sample QC report for the SARS-CoV-2 wastewater workflow. It combines FASTQ inspection, trimming, alignment, genome coverage, tracked mutation-site coverage, and sample metadata when available. It flags samples that may need review based on configurable reporting thresholds, but does not remove samples from downstream analysis.
   Code: `template_code/sample_qc_report.py`
17. Variant and Mutation Report
   Builds a mutation-level report from annotated SARS-CoV-2 variant calls. It summarizes passing mutations, observed tracked mutations, signature mutations, affected genes, allele-frequency distributions, and per-sample mutation burden. It creates report tables, SVG plots, and an HTML report for the final surveillance overview.
   Code: `template_code/variant_and_mutation_report.py`
18. Signature Mutation and Lineage Summary
   Summarizes SARS-CoV-2 lineage evidence from observed signature mutations. It combines annotated signature mutation calls with sample metadata and coverage QC, calculates per-sample lineage support scores from mutation allele fractions and signature weights, reports covered/observed/passing signature mutations per lineage, creates date/location summaries, and writes lineage-support tables and plots for the final surveillance overview.
   Code: `template_code/signature_mutation_and_lineage_summary.py`
19. SARS-CoV-2 Surveillance Overview
   Builds a high-level SARS-CoV-2 wastewater surveillance overview by combining sample QC, genome coverage, mutation calls, tracked/signature mutations, lineage-support summaries, and unaligned-read taxonomy results. It writes integrated per-sample and per-location summary tables, simple SVG overview plots, a JSON manifest, and an HTML report for quick review.
   Code: `template_code/sars_cov_2_surveillance_overview.py`
20. Final SARS-CoV-2 Report Index
   Collects the main outputs from the SARS-CoV-2 wastewater surveillance workflow and writes a final HTML index plus JSON/TSV manifests. The report links to validation, FASTQ QC, trimming, alignment, coverage, taxonomy, mutation, lineage, and surveillance overview outputs, and flags missing expected files without recomputing analysis.
   Code: `template_code/final_sars_cov_2_report_index.py`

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
