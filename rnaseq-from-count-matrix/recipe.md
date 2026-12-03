---
id: rnaseq-from-count-matrix
cloud_id: LveC9708eOuuRBJilklG
name: RNAseq from count matrix
version: 1
type: user
---

# RNAseq from count matrix

## What this recipe does
This recipe's main aim is RNAseq from count matrix. Validates the count matrix, the sample sheet, the contrast table and the optional annotation, matches the samples to the matrix columns, checks the contrasts against the sample sheet, and writes the cleaned tables used by the other nodes. Estimates DESeq2 size factors from the raw counts and writes the normalized counts. It also draws a PCA plot and a sample-distance plot from variance-stabilized counts, as sample-level quality control. Runs DESeq2 for each contrast in the validated contrast table, using the raw counts and the sample sheet’s covariates. For each contrast it writes the results table, MA, volcano and p-value plots, and an HTML report, plus a summary across contrasts. Assembles the final HTML report from the tables and plots of all earlier nodes: the setup, the counts per sample, the sample-level plots, and the results of each contrast.

## Steps
1. Data Input
   Collects the count matrix, the sample sheet and the contrast table, and optionally a gene annotation. The count matrix, sample sheet and contrast table are referenced by file name; no sequencing files are needed.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Inputs
   Validates the count matrix, the sample sheet, the contrast table and the optional annotation, matches the samples to the matrix columns, checks the contrasts against the sample sheet, and writes the cleaned tables used by the other nodes.
   Code: `template_code/validate_inputs.R`
4. Normalize Counts
   Estimates DESeq2 size factors from the raw counts and writes the normalized counts. It also draws a PCA plot and a sample-distance plot from variance-stabilized counts, as sample-level quality control.
   Code: `template_code/normalize_counts.R`
5. Differential Expression
   Runs DESeq2 for each contrast in the validated contrast table, using the raw counts and the sample sheet’s covariates. For each contrast it writes the results table, MA, volcano and p-value plots, and an HTML report, plus a summary across contrasts.
   Code: `template_code/differential_expression.R`
6. Final Report
   Assembles the final HTML report from the tables and plots of all earlier nodes: the setup, the counts per sample, the sample-level plots, and the results of each contrast.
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
