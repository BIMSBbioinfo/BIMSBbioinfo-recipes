---
id: pigx-rnaseq-from-count-matrix
cloud_id: HNgJ4fp01TOyfWJmwOhG
name: PiGx RNAseq from count matrix
version: 1
type: user
---

# PiGx RNAseq from count matrix

## What this recipe does
This recipe's main aim is PiGx RNAseq from count matrix. Validates the count matrix, the sample sheet, the analysis table and the optional annotation and organism, matches the samples to the matrix columns, and writes the cleaned tables used by the other nodes. Estimates the DESeq2 size factors (median-of-ratios) from the gene count matrix and writes the normalized counts and the size factors of each sample. Runs DESeq2 for every requested analysis on the count matrix, writes an HTML report with diagnostic plots and GO enrichment for each, and collates the results of all analyses. Gathers the input summary, the per-sample counts and size factors, and the differential expression results into one report, with links to every detailed report and result file.

## Steps
1. Data Input
   Collects the count matrix, the sample sheet, the comparisons to perform, and optionally the gene annotation and the organism.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Inputs
   Validates the count matrix, the sample sheet, the analysis table and the optional annotation and organism, matches the samples to the matrix columns, and writes the cleaned tables used by the other nodes.
   Code: `template_code/validate_inputs.R`
4. Normalize Counts
   Estimates the DESeq2 size factors (median-of-ratios) from the gene count matrix and writes the normalized counts and the size factors of each sample.
   Code: `template_code/normalize_counts.R`
5. Differential Expression Reports
   Runs DESeq2 for every requested analysis on the count matrix, writes an HTML report with diagnostic plots and GO enrichment for each, and collates the results of all analyses.
   Code: `template_code/differential_expression_reports.R`
6. Final Report
   Gathers the input summary, the per-sample counts and size factors, and the differential expression results into one report, with links to every detailed report and result file.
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