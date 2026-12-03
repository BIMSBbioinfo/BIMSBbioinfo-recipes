---
id: protein-expression-quantification
cloud_id: 20YYaDoeTC2dvXfUBtlw
name: Protein Expression Quantification
version: 1
type: user
---

# Protein Expression Quantification

## What this recipe does
This recipe's main aim is Protein Expression Quantification. Validates the protein quantification workflow inputs before analysis. It checks that the abundance matrix, sample metadata, contrast table, and optional annotation resources exist and are readable; verifies that sample names match between the abundance matrix and metadata; confirms that protein identifiers are present and unique; checks that abundance values are numeric and non-negative when present; summarizes missing values; and validates that requested contrasts refer to metadata columns and group labels that exist. Cleans the protein abundance matrix for downstream normalization and differential abundance analysis. It reads the validated abundance matrix and prepared sample metadata, identifies protein/sample columns, removes duplicate protein identifiers, preserves protein annotation columns, converts abundance values to numeric values, records missing-value patterns, filters proteins with excessive missingness, and writes a clean sample-ordered abundance matrix. Normalizes cleaned protein abundance values for downstream QC and differential abundance analysis. It reads the cleaned protein abundance matrix, applies log2 transformation, imputes missing values using a left-shifted low-abundance strategy, performs quantile or median normalization depending on the input setting, writes normalized protein abundances, and records imputation and normalization summaries. Collects the main outputs from the protein expression quantification workflow and writes a final HTML index plus a JSON manifest. The report links to input validation, prepared metadata, cleaned abundance matrices, normalized abundances, QC plots, differential protein abundance results, and significant protein summaries.

## Steps
1. Data Input
   Collects the quantitative proteomics input files and analysis settings. The workflow starts from a protein abundance matrix produced by upstream mass-spectrometry software, together with sample metadata, contrast definitions, optional protein annotations, and optional protein-set definitions for downstream enrichment.
2. Validate Protein Quant Inputs
   Validates the protein quantification workflow inputs before analysis. It checks that the abundance matrix, sample metadata, contrast table, and optional annotation resources exist and are readable; verifies that sample names match between the abundance matrix and metadata; confirms that protein identifiers are present and unique; checks that abundance values are numeric and non-negative when present; summarizes missing values; and validates that requested contrasts refer to metadata columns and group labels that exist.
   Code: `template_code/validate_protein_quant_inputs.py`
3. Prepare Sample Metadata
   Validates the protein quantification workflow inputs before analysis. It checks that the abundance matrix, sample metadata, contrast table, and optional annotation resources exist and are readable; verifies that sample names match between the abundance matrix and metadata; confirms that protein identifiers are present and unique; checks that abundance values are numeric and non-negative when present; summarizes missing values; and validates that requested contrasts refer to metadata columns and group labels that exist.
   Code: `template_code/prepare_sample_metadata.py`
4. Clean Protein Abundance Matrix
   Cleans the protein abundance matrix for downstream normalization and differential abundance analysis. It reads the validated abundance matrix and prepared sample metadata, identifies protein/sample columns, removes duplicate protein identifiers, preserves protein annotation columns, converts abundance values to numeric values, records missing-value patterns, filters proteins with excessive missingness, and writes a clean sample-ordered abundance matrix.
   Code: `template_code/clean_protein_abundance_matrix.py`
5. Normalize Protein Abundances
   Normalizes cleaned protein abundance values for downstream QC and differential abundance analysis. It reads the cleaned protein abundance matrix, applies log2 transformation, imputes missing values using a left-shifted low-abundance strategy, performs quantile or median normalization depending on the input setting, writes normalized protein abundances, and records imputation and normalization summaries.
   Code: `template_code/normalize_protein_abundances.py`
6. Differential Protein Abundance
   Runs differential protein abundance analysis for each contrast defined in the prepared contrast table. It uses normalized log2 protein abundances, compares numerator and denominator sample groups, computes mean abundance, log2 fold change, Welch t-test p-values, Benjamini-Hochberg adjusted p-values, significance calls, and writes one result table per contrast plus a global contrast summary.
   Code: `template_code/differential_protein_abundance.py`
7. Protein Abundance QC
   Generates quality-control summaries and plots for the protein abundance workflow. It uses the cleaned and normalized abundance matrices to summarize sample distributions, missingness, sample correlations, and metadata group structure. It writes QC tables, SVG plots, and an HTML report that can be linked from the final workflow index.
   Code: `template_code/protein_abundance_qc.py`
8. Summarize Significant Proteins
   Summarizes significant differentially abundant proteins across all contrasts. It reads the differential protein abundance results, collects significant proteins, annotates recurring hits across contrasts, separates up- and down-regulated proteins, compares against optional expected validation labels when available, and writes summary tables plus a compact HTML report.
   Code: `template_code/summarize_significant_proteins.py`
9. Protein Set Enrichment
   Tests whether significant differentially abundant proteins are enriched in predefined protein sets. It reads significant protein summaries, all tested differential abundance results, and the GMT protein-set file from the input configuration. For each contrast and direction, it performs over-representation analysis against the tested protein background and writes enrichment tables plus an HTML report.
   Code: `template_code/protein_set_enrichment.py`
10. Final Protein Expression Report Index
   Collects the main outputs from the protein expression quantification workflow and writes a final HTML index plus a JSON manifest. The report links to input validation, prepared metadata, cleaned abundance matrices, normalized abundances, QC plots, differential protein abundance results, and significant protein summaries.
   Code: `template_code/final_protein_expression_report_index.py`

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
