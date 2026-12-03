---
id: long-read-fastq
cloud_id: yBDTJBnQfgzy2HeWvHwZ
name: Long-read FASTQ
version: 1
type: user
---

# Long-read FASTQ

## What this recipe does
This recipe's main aim is Long-read FASTQ. Validates the long-read RNA-seq FASTQ workflow inputs before analysis. It checks the sample sheet, FASTQ files, sample metadata, genome FASTA, transcript FASTA, GTF annotation, isoform annotation, contrast definitions, gene sets, and alignment settings. The node writes validation reports and normalized input summaries for downstream QC, alignment, isoform assignment, and expression analysis. Inspects validated long-read RNA-seq FASTQ files and summarizes read-level quality characteristics. It reports read counts, read length distributions, N50, longest reads, approximate quality statistics, per-sample yield, and basic long-read suitability checks without removing samples or reads. Prepares clean sample metadata for long-read RNA-seq analysis. It reads the validated sample table, standardizes sample IDs, condition labels, replicate labels, platform, read type, and FASTQ paths, checks that samples are unique and compatible with the contrast table, and writes analysis-ready metadata for alignment, quantification, and differential isoform analysis. Collects the FASTQ-specific long-read RNA-seq outputs and the shared isoform-count analysis outputs into a final HTML report index and JSON manifest. It tracks FASTQ validation, read inspection, filtering, genome/transcript annotation checks, minimap2 alignment, alignment QC, isoform assignment, isoform count matrix construction, normalized counts, isoform QC, expressed isoforms, differential isoform expression, differential transcript usage, and functional gene-set enrichment.

## Steps
1. Data Input
   Collects long-read RNA-seq FASTQ files, sample metadata, genome and transcript annotation resources, contrast definitions, and optional gene sets. These inputs support validation, read QC, alignment, isoform assignment, isoform quantification, and downstream differential transcript analysis.
2. Validate Long-read FASTQ Inputs
   Validates the long-read RNA-seq FASTQ workflow inputs before analysis. It checks the sample sheet, FASTQ files, sample metadata, genome FASTA, transcript FASTA, GTF annotation, isoform annotation, contrast definitions, gene sets, and alignment settings. The node writes validation reports and normalized input summaries for downstream QC, alignment, isoform assignment, and expression analysis.
   Code: `template_code/validate_long_read_fastq_inputs.py`
3. Inspect Long-read FASTQ Files
   Inspects validated long-read RNA-seq FASTQ files and summarizes read-level quality characteristics. It reports read counts, read length distributions, N50, longest reads, approximate quality statistics, per-sample yield, and basic long-read suitability checks without removing samples or reads.
   Code: `template_code/inspect_long_read_fastq_files.py`
4. Prepare Sample Metadata
   Prepares clean sample metadata for long-read RNA-seq analysis. It reads the validated sample table, standardizes sample IDs, condition labels, replicate labels, platform, read type, and FASTQ paths, checks that samples are unique and compatible with the contrast table, and writes analysis-ready metadata for alignment, quantification, and differential isoform analysis.
   Code: `template_code/prepare_sample_metadata.py`
5. Check Genome and Transcript Annotation
   Checks that the genome FASTA, transcript FASTA, GTF annotation, and isoform annotation table are internally consistent. It verifies sequence names, transcript IDs, gene IDs, exon coordinates, transcript lengths, and isoform-to-gene mappings, then writes annotation summaries and consistency reports for downstream index building, read alignment, and isoform quantification.
   Code: `template_code/check_genome_and_transcript_annotation.py`
6. Filter Long Reads
   Filters long-read RNA-seq FASTQ files using lightweight read-level criteria before alignment. The node reads the prepared sample metadata, applies minimum read length and minimum mean quality filters, writes filtered FASTQ files, and records per-sample retention metrics for downstream long-read alignment.
   Code: `template_code/filter_long_reads.py`
7. Build Long-read Alignment Index
   Builds a minimap2 genome index for long-read RNA-seq alignment. The node reads the validated genome FASTA and alignment settings, creates a reusable .mmi index, records the minimap2 preset that downstream alignment should use, and writes logs plus a manifest for the align-long-reads node.
   Code: `template_code/build_long_read_alignment_index.py`
8. Align Long Reads
   Aligns filtered long-read RNA-seq reads to the indexed genome using minimap2. The node reads the filtered FASTQ manifest and minimap2 index manifest, applies the recorded long-read splice-alignment preset, writes sorted and indexed BAM files, stores per-sample alignment logs, and records a BAM manifest for downstream QC and isoform assignment.
   Code: `template_code/align_long_reads.py`
9. Assign Reads to Isoforms
   Assigns aligned long-read RNA-seq reads to annotated transcript isoforms. The node reads sorted BAM files from the alignment step and transcript models from the GTF annotation, compares each primary alignment to annotated exon structures, assigns each read to the best matching isoform, and writes per-read assignments plus per-sample isoform count summaries for downstream isoform count matrix construction.
   Code: `template_code/assign_reads_to_isoforms.py`
10. Assess Alignment QC
   Assesses long-read alignment quality from the sorted BAM files. The node reads the BAM manifest, runs samtools QC summaries, reports mapped reads, mapping percentage, primary mapped reads, per-contig alignment distribution, and warning-level QC flags, then writes tables, plots, and an HTML report for downstream review.
   Code: `template_code/assess_alignment_qc.py`
11. Build Isoform Count Matrix
   Builds the raw isoform-by-sample count matrix from long-read isoform assignments. The node combines per-sample isoform assignment summaries, preserves sample order from prepared metadata, writes a raw integer isoform count matrix plus auxiliary unique/ambiguous count matrices, and copies metadata/contrast files so the downstream count-analysis branch can start from this folder.
   Code: `template_code/build_isoform_count_matrix.py`
12. Validate Isoform  Count Data
   Validates and canonicalizes isoform count data for downstream long-read RNA-seq count analysis. The node accepts either FASTQ-derived isoform counts or user-provided isoform count tables, verifies sample matching, count integrity, contrast definitions, and transcript/gene annotation consistency, then writes standardized count, metadata, contrast, and isoform annotation files.
   Code: `template_code/validate_isoform__count_data.py`
13. Isoform Count QC
   Assesses quality of the standardized long-read isoform count matrix. The node summarizes library sizes, detected isoforms, count distributions, sample-to-sample correlations, condition-level count behavior, and low-count isoform patterns. It writes QC tables, warning reports, SVG plots, and an HTML report without removing samples or filtering the matrix.
   Code: `template_code/isoform_count_qc.py`
14. Standardize Isoform Count Matrix
   Standardizes validated long-read isoform count data into a clean analysis-ready count matrix. The node reads the canonical outputs from validate_isoform_count_data, reorders count columns to match coldata.tsv, enforces non-negative integer counts, removes all-zero isoforms, preserves transcript/gene metadata, and writes standardized matrices for normalization, QC, differential isoform expression, and transcript-usage analysis.
   Code: `template_code/standardize_isoform_count_matrix.py`
15. Summarize Expressed Isoforms
   Summarizes expressed isoforms from the standardized and normalized long-read isoform count data. The node identifies expressed isoforms using configurable count and sample-detection thresholds, summarizes expression by isoform and gene, reports dominant isoforms per gene, writes high-confidence expressed isoform tables, and creates an HTML report for downstream interpretation and enrichment analysis.
   Code: `template_code/summarize_expressed_isoforms.py`
16. Normalize Isoform Counts
   Normalizes standardized long-read isoform counts for downstream QC and differential analysis. The node estimates DESeq2 size factors from the standardized raw isoform count matrix, writes normalized isoform counts, per-sample size factors, transformed expression values, and normalization summaries while preserving isoform metadata and sample order.
   Code: `template_code/normalize_isoform_counts.R`
17. Differential Isoform Expression
   Runs differential isoform expression analysis for each contrast using DESeq2. The node reads standardized raw isoform counts, prepared sample metadata, contrast definitions, and isoform metadata; tests numerator versus denominator groups for each contrast; and writes DESeq2 result tables, significant isoform tables, normalized contrast counts, MA plots, volcano plots, p-value histograms, and an HTML report index.
   Code: `template_code/differential_isoform_expression.R`
18. Differential Transcript Usage
   Tests whether the relative usage of isoforms within the same gene changes between the groups defined in the contrast table. For each gene with at least two expressed isoforms, it compares isoform-count composition between numerator and denominator groups, writes gene-level DTU results, isoform-level usage changes, significant DTU tables, plots, and an HTML report index.
   Code: `template_code/differential_transcript_usage.R`
19. Functional / Gene Set Enrichment
   Runs over-representation analysis against a GMT gene-set file. It tests gene lists produced by the long-read workflow, including expressed genes, high-confidence expressed genes, genes with differential isoform expression, genes with differential transcript usage, and combined differential isoform/usage gene lists. It writes enrichment tables, significant pathway tables, SVG plots, and an HTML index.
   Code: `template_code/functional___gene_set_enrichment.py`
20. Final Long-read RNA-seq FASTQ Report Index
   Collects the FASTQ-specific long-read RNA-seq outputs and the shared isoform-count analysis outputs into a final HTML report index and JSON manifest. It tracks FASTQ validation, read inspection, filtering, genome/transcript annotation checks, minimap2 alignment, alignment QC, isoform assignment, isoform count matrix construction, normalized counts, isoform QC, expressed isoforms, differential isoform expression, differential transcript usage, and functional gene-set enrichment.
   Code: `template_code/final_long_read_rna_seq_fastq_report_index.py`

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
