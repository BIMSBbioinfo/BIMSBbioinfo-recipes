---
id: gene-set-overrepresentation-analysis
cloud_id: gMyfb59qydgsljyEpb4q
name: Gene-set Overrepresentation Analysis
version: 3
type: user
---

# Gene-set Overrepresentation Analysis

## What this recipe does
Analysis pipeline for Gene-set Overrepresentation Analysis. Starts from a selected gene list, tested background universe, species, and optional gene-set collection choices. It validates inputs, resolves gene identifiers, prepares the selected and background gene sets, retrieves pathway/function collections, performs overrepresentation testing, corrects p-values, summarizes enriched terms and supporting genes, generates plots, and writes a final report.

## Steps
1. Data Input
   Collects the selected gene list, tested background gene universe, species, identifier settings, gene-set source, filtering thresholds, and multiple-testing parameters for overrepresentation analysis. The selected-gene input may include duplicates, aliases, whitespace/case issues, or invalid identifiers; downstream validation resolves or reports these before enrichment testing.
2. Validate Gene-set Inputs
   Validates the inputs for gene-set overrepresentation analysis. It checks that the selected-gene, background-gene, optional differential-expression, and gene-set files exist and have the required columns; validates species, identifier type, gene-set source, size filters, FDR threshold, and multiple-testing method; trims gene identifiers; detects duplicates, missing values, whitespace/case issues, selected genes outside the tested background, and malformed GMT records; then writes cleaned input tables and validation reports for downstream identifier resolution and enrichment testing.
   Code: `template_code/validate_gene_set_inputs.R`
3. Prepare Selected Gene List
   Prepares the selected-gene list used for overrepresentation testing. It reads the selected-gene input or derives selected genes from a differential-expression table, trims whitespace, standardizes symbols, resolves simple known aliases, removes invalid rows and duplicates, keeps only genes present in the tested background universe, and writes an analysis-ready selected-gene table plus exclusion and audit reports.
   Code: `template_code/prepare_selected_gene_list.R`
4. Prepare Background Gene Universe
   Prepares the tested background gene universe for overrepresentation analysis. It reads the background-gene input or derives the universe from a differential-expression table, trims and standardizes identifiers, resolves simple known aliases, removes malformed and duplicate rows, records exclusions, and writes the analysis-ready background universe used as the statistical denominator for enrichment testing.
   Code: `template_code/prepare_background_gene_universe.R`
5. Retrieve Gene-set Collections
   Retrieves or loads gene-set collections for overrepresentation analysis. It reads the prepared selected-gene list and background universe, loads a custom GMT file or records the requested external collections, intersects each gene set with the tested background universe, applies minimum and maximum background-overlap size filters, and writes a test-ready gene-set membership table plus collection audit reports.
   Code: `template_code/retrieve_gene_set_collections.R`
6. Run Overrepresentation Test
   Runs the overrepresentation test for each retained gene set. It reads the prepared selected-gene list, background universe, and test-ready gene-set memberships; builds the 2x2 contingency table for each gene set; calculates selected/background overlaps, fold enrichment, odds ratio, Fisher exact p-value, hypergeometric p-value, and supporting genes; and writes unadjusted enrichment results for downstream multiple-testing correction.
   Code: `template_code/run_overrepresentation_test.R`
7. Adjust P-values
   Applies multiple-testing correction to the unadjusted overrepresentation results. It reads the configured correction method and FDR threshold, adjusts Fisher and hypergeometric p-values, assigns significance calls, ranks enriched gene sets, records the exact correction settings, and writes the corrected enrichment table for downstream summarization and plotting.
   Code: `template_code/adjust_p_values.R`
8. Summarize Enriched Terms
   Summarizes the adjusted overrepresentation results into review-ready tables. It separates significant and non-significant terms, ranks the top enriched functions/pathways, compacts supporting-gene lists, assigns concise enrichment labels, records the tested background and selected-gene counts, and writes summary tables plus an HTML report for plotting and final reporting.
   Code: `template_code/summarize_enriched_terms.R`
9. Plot Enrichment Results
   Creates plots for gene-set overrepresentation results. It reads the summarized enriched-term tables, selects the top terms, and generates bar plots for adjusted significance, fold enrichment, selected-gene overlap, and supporting-gene recurrence, using readable labels and fixed output dimensions. It writes plot files, a plot manifest, and an HTML plot report for the final workflow report.
   Code: `template_code/plot_enrichment_results.R`
10. Final ORA Report
   Collects the gene-set overrepresentation analysis outputs into a final report. It checks required result files, copies the main machine-readable tables into the outputs folder, records provenance and manifest information, links node reports and plots, and writes a browsable final HTML report for review.
   Code: `template_code/final_ora_report.R`
11. Data Output
   This will be automatically populated as the workflow runs.

## Environment
Dependencies are listed in:
- `env/python-requirements.txt`
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.

## Maintainers & Attribution
* **Created by:** Dr. Francesco Santini (Max Delbrück Center, Berlin)
* **Maintained by:** Akalin Lab team
