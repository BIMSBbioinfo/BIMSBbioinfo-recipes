---
id: crispr-screen-fastq
cloud_id: sJg1PFQT0esZwtw11FqJ
name: CRISPR Screen FASTQ
version: 1
type: user
---

# CRISPR Screen FASTQ

## What this recipe does
This recipe's main aim is CRISPR Screen FASTQ. Validates the FASTQ-level input bundle for a MAGeCK-based pooled CRISPR screen. It checks that the FASTQ manifest, sgRNA library, sample metadata, contrasts, optional control/reference files, and key analysis parameters are present and internally consistent. It also inspects FASTQ formatting and writes normalized manifests plus a validation report for downstream nodes. Inspects the validated CRISPR screen FASTQ files before sgRNA counting. It summarizes read depth, read lengths, base composition, quality scores, guide-position sequence properties, and the fraction of reads whose extracted guide sequence matches the sgRNA library. The node writes per-sample QC tables and a compact HTML report for deciding whether the FASTQ files are suitable for MAGeCK count. Prepares the CRISPR screen sample design from the validated FASTQ input metadata and contrast definitions. It writes a clean sample annotation table, resolved treatment/control sample groups for each contrast, MAGeCK-ready sample labels, and a summary of the experimental design for downstream MAGeCK count and MAGeCK test nodes. Collects the main outputs from the CRISPR screen count-table workflow and writes a final HTML index plus JSON and TSV manifests. The index links validation reports, sample design files, sgRNA count QC, MAGeCK inputs and outputs, summarized CRISPR hits, expected-hit recovery, pathway enrichment results, and screen plots.

## Steps
1. Data Input
   Collects the input files and analysis parameters for a MAGeCK-based pooled CRISPR screen starting from FASTQ reads. The inputs define the FASTQ samples, sgRNA library, sample design, contrasts, control guides, optional benchmark/reference files, and counting/analysis parameters used by downstream nodes.
2. Validate CRISPR FASTQ Inputs
   Validates the FASTQ-level input bundle for a MAGeCK-based pooled CRISPR screen. It checks that the FASTQ manifest, sgRNA library, sample metadata, contrasts, optional control/reference files, and key analysis parameters are present and internally consistent. It also inspects FASTQ formatting and writes normalized manifests plus a validation report for downstream nodes.
   Code: `template_code/validate_crispr_fastq_inputs.py`
3. Inspect CRISPR FASTQ Reads
   Inspects the validated CRISPR screen FASTQ files before sgRNA counting. It summarizes read depth, read lengths, base composition, quality scores, guide-position sequence properties, and the fraction of reads whose extracted guide sequence matches the sgRNA library. The node writes per-sample QC tables and a compact HTML report for deciding whether the FASTQ files are suitable for MAGeCK count.
   Code: `template_code/inspect_crispr_fastq_reads.py`
4. Prepare Sample Design
   Prepares the CRISPR screen sample design from the validated FASTQ input metadata and contrast definitions. It writes a clean sample annotation table, resolved treatment/control sample groups for each contrast, MAGeCK-ready sample labels, and a summary of the experimental design for downstream MAGeCK count and MAGeCK test nodes.
   Code: `template_code/prepare_sample_design.py`
5. Prepare MAGeCK Count Library
   Prepares the sgRNA library files required by MAGeCK count. It reads the validated guide library, checks guide IDs, target genes, sequences, sequence length, duplicate guides, duplicate sequences, and optional control-guide membership. It writes a MAGeCK-compatible no-header library file plus annotated library manifests for downstream FASTQ counting and QC.
   Code: `template_code/prepare_mageck_count_library.py`
6. Run MAGeCK Count
   Runs MAGeCK count on the validated CRISPR screen FASTQ files. It uses the prepared MAGeCK sgRNA library, sample order from the prepared design, guide-counting parameters from the input node, and writes a raw sgRNA-by-sample count matrix for downstream CRISPR screen analysis.
   Code: `template_code/run_mageck_count.py`
7. Standardize sgRNA Count Matrix
   Standardizes the raw sgRNA count matrix produced by MAGeCK count. It verifies sgRNA and gene columns, confirms sample names and sample order against the prepared design, checks that counts are non-negative integers, removes all-zero guides, and writes a clean count table compatible with the downstream CRISPR count-table analysis nodes.
   Code: `template_code/standardize_sgrna_count_matrix.py`
8. Validate CRISPR Screen Inputs
   Validates the CRISPR screen count-table inputs generated from FASTQ reads. It checks the standardized sgRNA count matrix, sample metadata, contrast definitions, guide library, optional control guides, gene sets, and expected-hit files. It confirms that counts are non-negative integers, samples match the prepared design, contrasts resolve to valid samples, and guides are represented in the library.
   Code: `template_code/validate_crispr_screen_inputs.py`
9. QC sgRNA Count Matrix
   Computes quality-control summaries for the standardized sgRNA count matrix. It reports sample depth, guide detection, zero fractions, count distribution statistics, library category counts, gene-level guide coverage, replicate correlations, and control-guide behavior.
   Code: `template_code/qc_sgrna_count_matrix.py`
10. Prepare MAGeCK Inputs
   Prepares MAGeCK test inputs from the standardized sgRNA count matrix and prepared sample design. It writes a MAGeCK-compatible count table, resolves each contrast into treatment and control sample groups, copies validated control sgRNAs when available, and writes command/config manifests for the MAGeCK test node.
   Code: `template_code/prepare_mageck_inputs.py`
11. Run MAGeCK Test
   Runs MAGeCK test for each prepared CRISPR screen contrast. It reads the MAGeCK command manifest, executes treatment-versus-control comparisons from the prepared count table, writes one output folder per contrast, captures stdout and stderr logs, checks for expected MAGeCK result files, and writes a run manifest for downstream hit summarization and plotting.
   Code: `template_code/run_mageck_test.py`
12. Summarize CRISPR Hits
   Summarizes gene-level MAGeCK test results across all CRISPR screen contrasts. It parses MAGeCK gene summary files, identifies significant negative-selection and positive-selection hits using the configured FDR threshold, ranks top genes per contrast, checks optional expected-hit and positive-control recovery tables, and writes consolidated hit tables plus an HTML summary report.
   Code: `template_code/summarize_crispr_hits.py`
13. Plot CRISPR Screen Results
   Creates volcano plots for each MAGeCK contrast using gene summary files and saves them as PNGs. Also compiles the top 10 hits per contrast into a combined TSV.
   Code: `template_code/plot_crispr_screen_results.py`
14. Gene Set / Pathway Enrichment
   Tests whether CRISPR screen hit genes are enriched in predefined gene sets or pathways. It reads consolidated MAGeCK hit summaries, separates negative-selection and positive-selection genes for each contrast, parses the input GMT gene-set file, performs hypergeometric enrichment tests, applies Benjamini-Hochberg correction, and writes enrichment tables plus an HTML report.
   Code: `template_code/gene_set___pathway_enrichment.py`
15. Final CRISPR Screen Report Index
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

