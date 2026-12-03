---
id: rnaseq-from-fastq
cloud_id: Tc76ochpGNUkSnbyKCia
name: RNAseq from FASTQ
version: 3
type: user
---

# RNAseq from FASTQ

## What this recipe does
This recipe's main aim is RNAseq from FASTQ. Validates the sample sheet, FASTQ files, contrast table, aligner choice and reference-genome request. It checks the contrasts against the sample sheet and writes a validation report plus cleaned tables for the downstream nodes. Trims adapters and low-quality bases from the FASTQ files of every sample with Trim Galore, handling single-end and paired-end samples, and records read counts before and after trimming. Provides the reference genome and gene annotation for the run, either by downloading the genome sequence and gene annotation for the chosen UCSC assembly or by using the user’s FASTA and GTF files. It checks the FASTA and GTF against each other and records the source and checksums of the files used. Assembles the final HTML report from the tables and plots of all earlier nodes: run settings, quality control for reads, trimming, alignment and counting, sample-level plots, and the results of each contrast.

## Steps
1. Data Input
   Collects the sample sheet, the contrast table, the aligner choice, and the reference genome, given either as a UCSC assembly name or as a FASTA and GTF file. FASTQ files are referenced by the sample sheet.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Inputs
   Validates the sample sheet, FASTQ files, contrast table, aligner choice and reference-genome request. It checks the contrasts against the sample sheet and writes a validation report plus cleaned tables for the downstream nodes.
   Code: `template_code/validate_inputs.R`
4. Trim Reads
   Trims adapters and low-quality bases from the FASTQ files of every sample with Trim Galore, handling single-end and paired-end samples, and records read counts before and after trimming.
   Code: `template_code/trim_reads.R`
5. Prepare Reference
   Provides the reference genome and gene annotation for the run, either by downloading the genome sequence and gene annotation for the chosen UCSC assembly or by using the user’s FASTA and GTF files. It checks the FASTA and GTF against each other and records the source and checksums of the files used.
   Code: `template_code/prepare_reference.R`
6. Read QC
   Runs FastQC on the raw FASTQ files of every sample and writes the HTML and zip reports, plus a summary table of read counts, read length, GC content and the status of each FastQC module.
   Code: `template_code/read_qc.R`
7. Build Genome Index
   Builds the alignment index for the chosen aligner (HISAT2 or STAR) from the prepared reference, and reuses a previously built index when the reference and tool version match.
   Code: `template_code/build_genome_index.R`
8. Align Reads
   Aligns the trimmed reads of every sample to the genome index with HISAT2 or STAR. It produces sorted, indexed BAM files, alignment statistics and per-sample logs.
   Code: `template_code/align_reads.R`
9. Count Reads
   Counts the aligned reads of every sample over the exons of each gene with GenomicAlignments. The library strandedness (unstranded, forward or reverse) is detected from the reads and the counting follows it. Only the primary alignment of each read is counted. Writes the gene-by-sample raw count matrix, per-sample assignment statistics, and the strandedness evidence.
   Code: `template_code/count_reads.R`
10. QC Summary
   Combines the FastQC reports, the trimming reports, and the alignment logs and flagstat files of every sample into one MultiQC report, and checks which result types the report contains.
   Code: `template_code/qc_summary.R`
11. Normalize Counts
   Estimates DESeq2 size factors from the raw counts and writes the normalized counts. It also draws a PCA plot and a sample-distance plot from variance-stabilized counts, as sample-level quality control.
   Code: `template_code/normalize_counts.R`
12. Differential Expression
   Runs DESeq2 for each contrast in the validated contrast table, using the raw counts and the sample sheet’s covariates. For each contrast it writes the results table, MA, volcano and p-value plots, and an HTML report, plus a summary across contrasts.
   Code: `template_code/differential_expression.R`
13. Final Report
   Assembles the final HTML report from the tables and plots of all earlier nodes: run settings, quality control for reads, trimming, alignment and counting, sample-level plots, and the results of each contrast.
   Code: `template_code/final_report.R`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt` (R >=4.4)
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.

## Maintainers & Attribution
* **Created by:** Dr. Francesco Santini (Max Delbrück Center, Berlin)
* **Maintained by:** Akalin Lab team
