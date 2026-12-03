---
id: long-read-counts
cloud_id: CsiN6fMGsMuPJRpUto7d
name: Long-read Counts
version: 1
type: user
---

# Long-read Counts

## What this recipe does
This recipe's main aim is Long-read Counts. Validates the user-provided inputs for a long-read isoform count workflow. The node checks that the isoform count matrix, sample metadata, contrast table, and transcript/gene annotation resources exist and are readable; verifies that count values are numeric non-negative integers; checks that sample names match between the count matrix and metadata; and writes validated path and summary files for downstream count-data validation. Prepares analysis-ready sample metadata for long-read isoform count analysis. The node reads the sample metadata and contrast table from the input node, validates sample IDs, experimental groups, replicates, and contrast definitions, then writes clean coldata.tsv, sample_metadata.tsv, contrasts.tsv, and metadata summary files for downstream isoform count validation and differential analysis. Checks transcript and gene annotation resources used by the long-read isoform count workflow. The node validates the genome FASTA, transcript FASTA, GTF annotation, and isoform annotation table, checks transcript/gene ID consistency, compares transcript lengths across resources, and writes standardized annotation summaries for downstream isoform count validation. Collects the count-table long-read RNA-seq outputs into a final HTML report index and JSON manifest. It tracks count input validation, sample metadata, transcript/gene annotation checks, validated isoform count data, standardized and normalized isoform matrices, QC summaries, expressed isoforms, differential isoform expression, differential transcript usage, and functional gene-set enrichment.

## Steps
1. Data Input
   Collects isoform-level count and abundance matrices, sample metadata, transcript annotation, contrast definitions, and gene sets. These inputs support validation, count standardization, normalization, differential isoform expression, differential transcript usage summaries, enrichment analysis, and final reporting.
2. Validate Isoform Count Inputs
   Validates the user-provided inputs for a long-read isoform count workflow. The node checks that the isoform count matrix, sample metadata, contrast table, and transcript/gene annotation resources exist and are readable; verifies that count values are numeric non-negative integers; checks that sample names match between the count matrix and metadata; and writes validated path and summary files for downstream count-data validation.
   Code: `template_code/validate_isoform_count_inputs.py`
3. Prepare Sample Metadata
   Prepares analysis-ready sample metadata for long-read isoform count analysis. The node reads the sample metadata and contrast table from the input node, validates sample IDs, experimental groups, replicates, and contrast definitions, then writes clean coldata.tsv, sample_metadata.tsv, contrasts.tsv, and metadata summary files for downstream isoform count validation and differential analysis.
   Code: `template_code/prepare_sample_metadata.py`
4. Check Transcript / Gene Annotation
   Checks transcript and gene annotation resources used by the long-read isoform count workflow. The node validates the genome FASTA, transcript FASTA, GTF annotation, and isoform annotation table, checks transcript/gene ID consistency, compares transcript lengths across resources, and writes standardized annotation summaries for downstream isoform count validation.
   Code: `template_code/check_transcript___gene_annotation.py`
5. Validate Isoform Count Data
   Validates and canonicalizes isoform count data for downstream long-read RNA-seq count analysis. The node accepts either FASTQ-derived isoform counts or user-provided isoform count tables, verifies sample matching, count integrity, contrast definitions, and transcript/gene annotation consistency, then writes standardized count, metadata, contrast, and isoform annotation files.
   Code: `template_code/validate_isoform_count_data.py`
6. Standardize Isoform Count Matrix
   Standardizes validated long-read isoform count data into a clean analysis-ready count matrix. The node reads the canonical outputs from validate_isoform_count_data, reorders count columns to match coldata.tsv, enforces non-negative integer counts, removes all-zero isoforms, preserves transcript/gene metadata, and writes standardized matrices for normalization, QC, differential isoform expression, and transcript-usage analysis.
   Code: `template_code/standardize_isoform_count_matrix.py`
7. Isoform Count QC
   Assesses quality of the standardized long-read isoform count matrix. The node summarizes library sizes, detected isoforms, count distributions, sample-to-sample correlations, condition-level count behavior, and low-count isoform patterns. It writes QC tables, warning reports, SVG plots, and an HTML report without removing samples or filtering the matrix.
   Code: `template_code/isoform_count_qc.py`
8. Normalize Isoform Counts
   Normalizes standardized long-read isoform counts for downstream QC and differential analysis. The node estimates DESeq2 size factors from the standardized raw isoform count matrix, writes normalized isoform counts, per-sample size factors, transformed expression values, and normalization summaries while preserving isoform metadata and sample order.
   Code: `template_code/normalize_isoform_counts.R`
9. Summarize Expressed Isoforms
   Summarizes expressed isoforms from the standardized and normalized long-read isoform count data. The node identifies expressed isoforms using configurable count and sample-detection thresholds, summarizes expression by isoform and gene, reports dominant isoforms per gene, writes high-confidence expressed isoform tables, and creates an HTML report for downstream interpretation and enrichment analysis.
   Code: `template_code/summarize_expressed_isoforms.py`
10. Differential Isoform Expression
   Runs differential isoform expression analysis for each contrast using DESeq2. The node reads standardized raw isoform counts, prepared sample metadata, contrast definitions, and isoform metadata; tests numerator versus denominator groups for each contrast; and writes DESeq2 result tables, significant isoform tables, normalized contrast counts, MA plots, volcano plots, p-value histograms, and an HTML report index.
   Code: `template_code/differential_isoform_expression.R`
11. Differential Transcript Usage
   Tests whether the relative usage of isoforms within the same gene changes between the groups defined in the contrast table. For each gene with at least two expressed isoforms, it compares isoform-count composition between numerator and denominator groups, writes gene-level DTU results, isoform-level usage changes, significant DTU tables, plots, and an HTML report index.
   Code: `template_code/differential_transcript_usage.R`
12. Functional / Gene Set Enrichment
   Runs over-representation analysis against a GMT gene-set file. It tests gene lists produced by the long-read workflow, including expressed genes, high-confidence expressed genes, genes with differential isoform expression, genes with differential transcript usage, and combined differential isoform/usage gene lists. It writes enrichment tables, significant pathway tables, SVG plots, and an HTML index.
   Code: `template_code/functional___gene_set_enrichment.py`
13. Final Long-read RNA-seq Counts Report Index
   Collects the count-table long-read RNA-seq outputs into a final HTML report index and JSON manifest. It tracks count input validation, sample metadata, transcript/gene annotation checks, validated isoform count data, standardized and normalized isoform matrices, QC summaries, expressed isoforms, differential isoform expression, differential transcript usage, and functional gene-set enrichment.
   Code: `template_code/final_long_read_rna_seq_counts_report_index.py`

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
