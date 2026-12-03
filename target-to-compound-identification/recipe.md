---
id: target-to-compound-identification
cloud_id: Ce6SPbZnJHRbJdn51Ojh
name: Target-to-compound Identification
version: 2
type: user
---

# Target-to-compound Identification

## What this recipe does
Analysis pipeline for Target-to-compound Identification. Finds compounds that can be used to test a biological target. The workflow resolves the target identifier, retrieves ChEMBL target/assay/activity evidence, optionally enriches compound structures and properties from PubChem, filters assay context by species/mechanism/activity type, checks available off-target/selectivity evidence, ranks candidate compounds by potency and evidence quality, and writes a shortlist with assay details, references, structures, and evidence gaps. Missing selectivity data is reported as unknown_selectivity, not inferred.

## Steps
1. Data Input
   Collects the target, species, desired mechanism, ChEMBL activity filters, mechanism vocabulary, selectivity policy, ranking weights, and report settings for target-to-compound identification. These inputs define how the workflow resolves a biological target, retrieves compounds and measured activities, filters assay context, evaluates mechanism/selectivity evidence, ranks candidate test compounds, and reports evidence gaps. Missing off-target evidence must remain unknown_selectivity.
2. Validate Target-to-compound Inputs
   Validates the target-to-compound recipe inputs before any public database retrieval. It checks the target request, assay/activity filters, mechanism vocabulary, selectivity settings, ranking weights, and report settings; writes standardized validated input tables to data/processed/; and stops only on true blocking errors.
   Code: `template_code/validate_target_to_compound_inputs.R`
3. Resolve Target Identifier
   Resolves the requested target identifier into candidate ChEMBL target records. It accepts gene symbols, UniProt accessions, Ensembl IDs, or direct ChEMBL target IDs, queries the ChEMBL target API, keeps organism and component metadata, ranks target-resolution candidates, and writes the selected target plus all candidate mappings for downstream activity retrieval.
   Code: `template_code/resolve_target_identifier.py`
4. Retrieve ChEMBL Target Metadata
   Retrieves detailed ChEMBL metadata for the resolved target record. It records target type, organism, components, UniProt accessions, component synonyms, cross-references, and useful provenance so downstream activity and mechanism nodes know exactly which ChEMBL target was used.
   Code: `template_code/retrieve_chembl_target_metadata.py`
5. Retrieve Target Activities and Assays
   Retrieves measured ChEMBL activity records for the resolved target and joins assay metadata. It keeps raw activity records, annotates standardized potency in nM, attaches assay confidence/context, records exact retrieval provenance, and writes a target-level activity table for filtering and compound ranking downstream.
   Code: `template_code/retrieve_target_activities_and_assays.py`
6. Retrieve Target Mechanism Annotation
   Retrieves ChEMBL mechanism-of-action annotations for compounds linked to the resolved target. It compares ChEMBL action terms against the requested mechanism vocabulary, labels mechanism matches as preferred, compatible, cautionary, excluded, unmatched, or not evaluated, and writes compound-level mechanism evidence for downstream compound deduplication and ranking.
   Code: `template_code/retrieve_target_mechanism_annotation.py`
7. Standardize and Deduplicate Compounds
   Collapses retrieved target activity rows into one candidate-compound record per ChEMBL molecule. It joins mechanism annotations, keeps the best on-target potency and evidence counts, marks mechanism-match status, preserves source activity IDs, and writes a deduplicated compound table for structure/property retrieval and downstream filtering.
   Code: `template_code/standardize_and_deduplicate_compounds.R`
8. Retrieve Compound Structures and Properties
   Retrieves ChEMBL molecule records and PubChem properties for the strongest deduplicated candidate compounds. It adds canonical/isomeric SMILES, InChIKey, molecular formula, molecular weight, logP/TPSA/HBD/HBA where available, clinical phase, approval/safety metadata, and structure provenance for downstream filtering, ranking, and reporting.
   Code: `template_code/retrieve_compound_structures_and_properties.py`
9. Retrieve Off-target and Selectivity Evidence
   Retrieves ChEMBL activity records for each candidate compound against targets other than the requested target. It summarizes best off-target potency, counts potent off-targets, estimates measured selectivity when possible, and explicitly labels compounds with no off-target measurements as unknown_selectivity.
   Code: `template_code/retrieve_off_target_and_selectivity_evidence.py`
10. Filter Assay Context
   Filters the raw ChEMBL target activity table using the validated assay/activity rules. It keeps relevant activity records for the requested species and target context, annotates which filters each row passed, computes an assay relevance score, and writes compound-level filtered activity evidence for downstream deterministic ranking.
   Code: `template_code/filter_assay_context.R`
11. Rank Candidate Test Compounds
   Ranks candidate compounds deterministically for testing the requested target. It combines potency, target/assay confidence, assay relevance, mechanism match, evidence depth, selectivity support, and basic property cautions. It never treats missing selectivity as favorable; missing off-target evidence remains unknown_selectivity.
   Code: `template_code/rank_candidate_test_compounds.R`
12. Plot Target-compound Results
   Creates plots for the target-to-compound workflow. It visualizes the ranked compound shortlist, potency versus ranking score, ranking component scores, mechanism classes, selectivity labels, and evidence-gap categories. It writes PNG plots, a plot manifest, a plotting summary, and an HTML plot index without changing compound ranks or evidence labels.
   Code: `template_code/plot_target_compound_results.R`
13. Summarize Evidence Gaps
   Summarizes evidence gaps and review flags for the ranked compound shortlist. It identifies missing or weak mechanism evidence, unknown selectivity, potent off-target activity, missing structures/properties, weak assay support, and property liabilities, then writes a compound-level review table plus a compact flag summary for the final report.
   Code: `template_code/summarize_evidence_gaps.R`
14. Final Target-to-compound Report
   Collects the target-to-compound workflow outputs into a final report. It exports compact machine-readable result tables, records data provenance and evidence caveats, checks that required outputs exist, links the generated plots, and writes outputs/report.html. It does not rerank compounds or change any upstream evidence labels.
   Code: `template_code/final_target_to_compound_report.R`
15. Data Output
   This will be automatically populated as the workflow runs.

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
