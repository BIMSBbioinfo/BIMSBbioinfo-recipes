---
id: crispr-screen-counts
cloud_id: G0egjeIJbKBx6RI0QmuX
name: CRISPR Screen Counts
version: 1
type: user
---

# CRISPR Screen Counts

## What this recipe does
This recipe's main aim is CRISPR Screen Counts. This script reads input.json, validates CRISPR screen input files and parameters, and writes a CSV validation report plus summary/manifests into validate_crispr_screen_inputs/. It checks count tables, library tables, sample metadata, contrasts, optional control lists, gene sets, and expected hits, then saves a JSON summary and exits with an error if validation failed. Creates clean sample and contrast design tables for a count-table CRISPR screen. It reads the sample metadata and contrast definitions from the input configuration, verifies that contrast sample names exist in the metadata, preserves sample-level fields such as condition, treatment, replicate, timepoint, and batch, and writes design files for downstream MAGeCK input preparation. Computes quality-control metrics for a pooled CRISPR sgRNA count matrix. It checks library depth, detected and missing sgRNAs, count distributions, guide coverage per gene, optional control-guide behavior, and sample-to-sample count correlations. The node writes TSV summaries, a JSON manifest, and a small HTML QC report for downstream MAGeCK input preparation and final reporting. Collects the main outputs from the CRISPR screen count-table workflow and writes a final HTML index plus JSON and TSV manifests. The index links validation reports, sample design files, sgRNA count QC, MAGeCK inputs and outputs, summarized CRISPR hits, expected-hit recovery, pathway enrichment results, and screen plots.

## Steps
1. Data Input
   Collects the input files and analysis parameters for a MAGeCK-based pooled CRISPR screen from sgRNA count tables. The node defines the raw sgRNA count matrix, sgRNA-to-gene library annotation, sample metadata, treatment/control contrasts, optional control-guide lists, optional gene sets, and MAGeCK analysis settings used by downstream validation, QC, MAGeCK testing, hit summarization, and final reporting nodes.
2. Validate CRISPR Screen Inputs
   This script reads input.json, validates CRISPR screen input files and parameters, and writes a CSV validation report plus summary/manifests into validate_crispr_screen_inputs/. It checks count tables, library tables, sample metadata, contrasts, optional control lists, gene sets, and expected hits, then saves a JSON summary and exits with an error if validation failed.
   Code: `template_code/validate_crispr_screen_inputs.py`
3. Prepare Sample Design
   Creates clean sample and contrast design tables for a count-table CRISPR screen. It reads the sample metadata and contrast definitions from the input configuration, verifies that contrast sample names exist in the metadata, preserves sample-level fields such as condition, treatment, replicate, timepoint, and batch, and writes design files for downstream MAGeCK input preparation.
   Code: `template_code/prepare_sample_design.py`
4. QC sgRNA Count Matrix
   Computes quality-control metrics for a pooled CRISPR sgRNA count matrix. It checks library depth, detected and missing sgRNAs, count distributions, guide coverage per gene, optional control-guide behavior, and sample-to-sample count correlations. The node writes TSV summaries, a JSON manifest, and a small HTML QC report for downstream MAGeCK input preparation and final reporting.
   Code: `template_code/qc_sgrna_count_matrix.py`
5. Prepare MAGeCK Inputs
   Prepares validated input files for MAGeCK analysis. It creates a clean sgRNA count table with MAGeCK-compatible sgRNA, Gene, and sample-count columns; reads the prepared sample and contrast design tables; verifies that all treatment and control samples are present; copies optional negative-control sgRNA lists; and writes one execution manifest row per contrast for the downstream MAGeCK test node.
   Code: `template_code/prepare_mageck_inputs.py`
6. Run MAGeCK Test
   Runs MAGeCK test for each prepared CRISPR screen contrast. It reads the MAGeCK command manifest, executes treatment-versus-control comparisons from the prepared count table, writes one output folder per contrast, captures stdout and stderr logs, checks for expected MAGeCK result files, and writes a run manifest for downstream hit summarization and plotting.
   Code: `template_code/run_mageck_test.py`
7. Summarize CRISPR Hits
   Summarizes gene-level MAGeCK test results across all CRISPR screen contrasts. It parses MAGeCK gene summary files, identifies significant negative-selection and positive-selection hits using the configured FDR threshold, ranks top genes per contrast, checks optional expected-hit and positive-control recovery tables, and writes consolidated hit tables plus an HTML summary report.
   Code: `template_code/summarize_crispr_hits.py`
8. Plot CRISPR Screen Results
   Tests whether CRISPR screen hit genes are enriched in predefined gene sets or pathways. It reads consolidated MAGeCK hit summaries, separates negative-selection and positive-selection genes for each contrast, parses the input GMT gene-set file, performs hypergeometric enrichment tests, applies Benjamini-Hochberg correction, and writes enrichment tables plus an HTML report.
   Code: `template_code/plot_crispr_screen_results.py`
9. Gene Set / Pathway Enrichment
   Tests whether CRISPR screen hit genes are enriched in predefined gene sets or pathways. It reads consolidated MAGeCK hit summaries, separates negative-selection and positive-selection genes for each contrast, parses the input GMT gene-set file, performs hypergeometric enrichment tests, applies Benjamini-Hochberg correction, and writes enrichment tables plus an HTML report.
   Code: `template_code/gene_set___pathway_enrichment.py`
10. Final CRISPR Screen Report Index
   Collects the main outputs from the CRISPR screen count-table workflow and writes a final HTML index plus JSON and TSV manifests. The index links validation reports, sample design files, sgRNA count QC, MAGeCK inputs and outputs, summarized CRISPR hits, expected-hit recovery, pathway enrichment results, and screen plots.
   Code: `template_code/final_crispr_screen_report_index.py`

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
