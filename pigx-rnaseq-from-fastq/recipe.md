---
id: pigx-rnaseq-from-fastq
cloud_id: S4zR55udiK2e6lW9K39Z
name: PiGx RNAseq from FASTQ
version: 3
type: user
---

# PiGx RNAseq from FASTQ

## What this recipe does
This recipe's main aim is PiGx RNAseq from FASTQ. Validates the sample sheet, FASTQ files, analysis table, aligner and reference request, and writes the cleaned sample and analysis tables and the run settings used by the other nodes. Obtains the reference genome, gene annotation and transcript sequences, from a UCSC assembly or from the user’s files, and extracts transcript sequences from the genome and annotation when none are given. Trims adapters and filters low-quality reads of every sample with fastp, and writes the trimmed reads, a quality report for each sample, and a summary of reads kept and removed. Gathers the setup, quality-control tables, expression summaries and the differential expression results of the whole run into one report, with links to every detailed report and result file.

## Steps
1. Data Input
   Collects the sample sheet, the comparisons to perform, the aligner, and the reference genome and annotation, given either as a UCSC assembly name or as FASTA, GTF and optional cDNA files. FASTQ files are referenced by the sample sheet.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Inputs
   Validates the sample sheet, FASTQ files, analysis table, aligner and reference request, and writes the cleaned sample and analysis tables and the run settings used by the other nodes.
   Code: `template_code/validate_inputs.R`
4. Prepare Reference
   Obtains the reference genome, gene annotation and transcript sequences, from a UCSC assembly or from the user’s files, and extracts transcript sequences from the genome and annotation when none are given.
   Code: `template_code/prepare_reference.R`
5. Trim and QC Reads
   Trims adapters and filters low-quality reads of every sample with fastp, and writes the trimmed reads, a quality report for each sample, and a summary of reads kept and removed.
   Code: `template_code/trim_and_qc_reads.R`
6. Check Annotation
   Checks that the gene annotation, transcript sequences and genome sequence can be read and agree with each other (sequence names and transcript identifiers), writes annotation statistics, and archives a copy of the three files with the results.
   Code: `template_code/check_annotation.R`
7. Build Genome Index
   Builds the HISAT2 or STAR genome index from the reference genome and annotation, reusing an index built earlier for the same reference and tool version.
   Code: `template_code/build_genome_index.R`
8. Build Salmon Index
   Builds the Salmon index of the transcript sequences, reusing an index built earlier for the same sequences and Salmon version.
   Code: `template_code/build_salmon_index.R`
9. Align Reads, Index BAM
   Aligns the trimmed reads of every sample to the genome with HISAT2 or STAR, writes sorted and indexed BAM files, and reports the alignment statistics of each sample.
   Code: `template_code/align_reads__index_bam.R`
10. Salmon Quantification
   Quantifies transcript and gene abundances of each sample with Salmon on the trimmed reads, using automatic library type detection and sequence and GC bias correction, and summarizes the mapping of each sample.
   Code: `template_code/salmon_quantification.R`
11. Detect Strandedness
   Detects whether the library is unstranded or strand-specific (forward or reverse) from the orientation of the aligned reads relative to the annotated genes, and records the result for the counting and coverage steps.
   Code: `template_code/detect_strandedness.R`
12. Importing Salmon Counts
   Imports the Salmon quantifications of all samples with tximport and writes the count matrices and the TPM matrices, for transcripts and for genes.
   Code: `template_code/importing_salmon_counts.R`
13. MultiQC
   Collects the quality-control results of the pipeline (fastp, alignment, samtools and Salmon) into a single MultiQC report.
   Code: `template_code/multiqc.R`
14. Count Reads
   Counts the aligned reads of each sample over the exons of each gene with GenomicAlignments summarizeOverlaps, using the detected strandedness, and writes the gene-by-sample count matrix with per-sample assignment statistics.
   Code: `template_code/count_reads.R`
15. Compute Coverage
   Computes genome coverage tracks (bigWig) for every sample with megadepth: one track of all reads and one track for each strand, following the detected library strandedness.
   Code: `template_code/compute_coverage.R`
16. Normalize Counts
   Estimates the DESeq2 size factors (median-of-ratios) from the gene count matrix and writes the normalized counts and the size factors of each sample.
   Code: `template_code/normalize_counts.R`
17. Differential Expression Reports
   Runs DESeq2 for every requested analysis on the gene counts, the Salmon transcript counts and the Salmon gene counts, writes an HTML report with diagnostic plots and GO enrichment for each, and collates the results of all analyses.
   Code: `template_code/differential_expression_reports.R`
18. Final Report
   Gathers the setup, quality-control tables, expression summaries and the differential expression results of the whole run into one report, with links to every detailed report and result file.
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