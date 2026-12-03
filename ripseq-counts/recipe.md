---
id: ripseq-counts
cloud_id: 9sLqk3gEGgtSeByQj9Jw
name: RIPseq Counts
version: 1
type: user
---

# RIPseq Counts

## What this recipe does
This recipe's main aim is RIPseq Counts. Validates the RIP-seq count-table inputs before analysis. It checks that the count matrix, sample metadata, contrast table, and optional annotation resources exist; verifies that gene IDs are present and unique; confirms that count values are numeric non-negative integers; checks that sample names match between count matrix and metadata; validates RIP-specific metadata fields such as assay and condition; and confirms that each contrast refers to valid metadata columns and group labels. Creates analysis-ready sample metadata and contrast tables for the RIP-seq count workflow. It reads the sample metadata and RIP-specific contrasts from input.json, validates sample IDs, preserves RIP metadata such as condition, assay, antibody, batch, and replicate, checks subset-aware contrasts, writes a clean coldata.tsv, copies the contrast table, and records a metadata summary for downstream count standardization, normalization, QC, and RIP enrichment analysis. Creates an analysis-ready RIP-seq raw count matrix from the validated count table. It checks feature IDs, numeric non-negative integer counts, removes all-zero genes, orders sample columns according to the prepared metadata, attaches gene names/annotations when available, and writes standardized count and gene metadata files for normalization and RIP enrichment analysis. Collects the main RIP-seq workflow outputs into one final report folder. It writes an HTML index and JSON/TSV manifests linking validation, metadata, standardized counts, normalized counts, QC plots, RIP enrichment results, enriched RNA summaries, and gene-set enrichment outputs.

## Steps
1. Data Input
   Collects the RIP-seq count-table inputs and analysis settings. The workflow starts from a gene-level raw count matrix, sample metadata describing RIP/input samples and experimental conditions, RIP-specific contrast definitions, optional gene annotations, and optional gene sets for enrichment. These inputs are saved in input.json and used by downstream nodes for validation, count standardization, normalization, RIP enrichment analysis, QC plots, enriched RNA summaries, gene-set enrichment, and final reporting.
2. Validate RIP-seq Count Inputs
   Validates the RIP-seq count-table inputs before analysis. It checks that the count matrix, sample metadata, contrast table, and optional annotation resources exist; verifies that gene IDs are present and unique; confirms that count values are numeric non-negative integers; checks that sample names match between count matrix and metadata; validates RIP-specific metadata fields such as assay and condition; and confirms that each contrast refers to valid metadata columns and group labels.
   Code: `template_code/validate_rip_seq_count_inputs.py`
3. Prepare Sample Metadata
   Creates analysis-ready sample metadata and contrast tables for the RIP-seq count workflow. It reads the sample metadata and RIP-specific contrasts from input.json, validates sample IDs, preserves RIP metadata such as condition, assay, antibody, batch, and replicate, checks subset-aware contrasts, writes a clean coldata.tsv, copies the contrast table, and records a metadata summary for downstream count standardization, normalization, QC, and RIP enrichment analysis.
   Code: `template_code/prepare_sample_metadata.py`
4. Standardize RIP Count Matrix
   Creates an analysis-ready RIP-seq raw count matrix from the validated count table. It checks feature IDs, numeric non-negative integer counts, removes all-zero genes, orders sample columns according to the prepared metadata, attaches gene names/annotations when available, and writes standardized count and gene metadata files for normalization and RIP enrichment analysis.
   Code: `template_code/standardize_rip_count_matrix.py`
5. Normalize RIP Counts
   Normalizes the standardized RIP-seq raw count matrix using median-ratio size factors. It preserves the prepared sample order, writes normalized counts, log2 normalized counts, per-sample size factors, and a normalization summary for downstream RIP-seq QC and RIP enrichment analysis.
   Code: `template_code/normalize_rip_counts.py`
6. RIP Enrichment Analysis
   Tests RIP-seq contrasts defined in the prepared contrast table. For each contrast, it compares normalized RIP/input or condition-specific RIP signal, computes log2 fold change, group means, permutation/Welch-style p-values, Benjamini-Hochberg adjusted p-values, significance calls, and writes one result table and HTML summary per contrast.
   Code: `template_code/rip_enrichment_analysis.R`
7. RIP-seq QC
   Generates quality-control summaries for the RIP-seq count workflow. It reports library sizes, detected genes, size factors, normalized-count distributions, sample correlations, assay/condition-level summaries, and basic RIP-vs-input signal diagnostics. Outputs are written as TSV tables, SVG plots, a JSON summary, and an HTML QC report.
   Code: `template_code/rip_seq_qc.py`
8. Summarize Enriched RNAs
   Collects significant RIP-enriched RNAs across all contrasts, summarizes enrichment direction, ranks recurrent enriched RNAs, adds available gene annotations, optionally checks expected enriched RNAs, and writes compact tables plus an HTML summary report for downstream gene-set enrichment and final reporting.
   Code: `template_code/summarize_enriched_rnas.py`
9. Gene Set Enrichment
   Collects significant RIP-enriched RNAs across all contrasts, summarizes enrichment direction, ranks recurrent enriched RNAs, adds available gene annotations, optionally checks expected enriched RNAs, and writes compact tables plus an HTML summary report for downstream gene-set enrichment and final reporting.
   Code: `template_code/gene_set_enrichment.py`
10. Final RIP-seq Report Index
   Collects the main RIP-seq workflow outputs into one final report folder. It writes an HTML index and JSON/TSV manifests linking validation, metadata, standardized counts, normalized counts, QC plots, RIP enrichment results, enriched RNA summaries, and gene-set enrichment outputs.
   Code: `template_code/final_rip_seq_report_index.py`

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
