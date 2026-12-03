---
id: cancer-drug-target-prioritization
cloud_id: ZRnrVltB1vGQ0G0xwYvh
name: Cancer Drug Target Prioritization
version: 3
type: user
---

# Cancer Drug Target Prioritization

## What this recipe does
This recipe prioritizes candidate cancer drug targets using a transparent, rule-based scoring workflow. It starts from one or more human gene symbols, a cancer type, and an optional therapeutic modality, then validates identifiers, maps the cancer context to TCGA/GDC, DepMap, GTEx/HPA, Open Targets, and ChEMBL resources, and collects evidence for dependency, patient relevance, tumour-versus-normal expression, normal-tissue safety, tractability, clinical precedent, and literature support.
The workflow applies eligibility and safety gates before ranking, calculates deterministic 0-100 scores with explicit component scores, assesses confidence, benchmarks the results against known and poor targets, and generates ranked tables, target cards, plots, provenance records, scoring-rule records, and validation fixtures. LLM-based literature nodes are used to extract PMID-traceable qualitative evidence labels and short explanations from retrieved abstracts.

## Steps
1. Data Input
   Collects the candidate target gene list, cancer type, optional therapeutic modality, scoring rules, reviewed mapping/configuration tables, frozen source-evidence tables, literature cache, and benchmark target set. These inputs are saved in input.json and used by downstream nodes to validate identifiers, map the cancer type to datasets, compute evidence features, apply safety/eligibility gates, calculate deterministic target scores, and generate ranked target reports.
2. Validate Gene and Cancer Inputs
   Validates the requested human target genes, cancer type, optional modality, and required reference/configuration files. It initializes the workflow project structure, copies or standardizes configuration resources, maps input genes to approved HGNC identifiers, rejects unknown or ambiguous symbols, records source versions, and writes validated gene/cancer inputs for downstream evidence collection and scoring.
   Code: `template_code/validate_gene_and_cancer_inputs.R`
3. Cancer and Dataset Mapper
   Maps the validated cancer type to explicit dataset identifiers using a manually reviewed cancer mapping table. It writes the TCGA/GDC project, DepMap lineage/subtype, GTEx and Human Protein Atlas normal-tissue context, Open Targets EFO disease identifier, critical normal tissues, optional validation cohorts, provenance, and mapping QC outputs for downstream evidence collection nodes.
   Code: `template_code/cancer_and_dataset_mapper.R`
4. Open Targets Annotation
   Annotates validated targets with Open Targets-derived evidence for the mapped cancer context. It extracts target annotations, disease-specific evidence sources, tractability by modality, known drugs, maximum clinical phase, drug modality, safety annotations, subcellular location, publication seeds, and clinical precedent. The Open Targets overall association score is retained only for display/supporting context and is explicitly excluded from scoring.
   Code: `template_code/open_targets_annotation.R`
5. DepMap Dependency Analysis
   Calculates DepMap dependency evidence for each validated target in the mapped cancer lineage. It uses Chronos gene-effect values, dependency probabilities, cell-line metadata, and common-essential annotations to produce raw dependency metrics, lineage selectivity, sample-count confidence labels, common-essential flags, outlier cell lines, and structured feature records for downstream scoring.
   Code: `template_code/depmap_dependency_analysis.R`
6. TCGA/GDC patient-genomics analysis
   Summarizes patient-genomics evidence for each validated target in the mapped TCGA/GDC cancer cohort. It calculates tumour expression, mutation and copy-number frequencies, mechanism-compatible alteration frequency using the reviewed mechanism rules table, subtype enrichment, broad versus biomarker-defined population context, and non-scoring survival summaries. All scoring-relevant values are written with raw values, normalized subscores, source version, retrieval date, sample counts, and rule versions.
   Code: `template_code/tcga_gdc_patient_genomics_analysis.R`
7. Tumour-versus-normal RNA analysis
   Calculates tumour-versus-normal RNA expression evidence for each validated target in the mapped cancer context. Direct tumour-normal fold changes are computed only from a harmonized tumour/normal compendium, while GTEx-style normal tissue distributions are used separately for normal-tissue and critical-tissue expression context. The node writes raw expression values, fold changes, normal-tissue summaries, provenance, warnings, and an HTML report for downstream deterministic scoring.
   Code: `template_code/tumour_versus_normal_rna_analysis.R`
8. Normal Tissue and Protein Safety
   Assesses normal-tissue and protein-level safety evidence for each validated target. The node uses normal-tissue RNA/protein summaries, critical-tissue mappings, cell-type notes, and Open Targets safety annotations to produce RNA safety subscores, protein safety subscores, tissue-specific flags, missing-data flags, curated toxicity warnings, raw values, provenance, and an HTML report. Open Targets safety evidence is treated as a warning/penalty source, not as a positive scoring feature.
   Code: `template_code/normal_tissue_and_protein_safety.R`
9. PubMed Literature Retrieval
   Retrieves PubMed literature records for each validated target gene in the mapped cancer context using NCBI E-utilities. It builds predefined query families, retrieves PMID-level metadata and abstracts, deduplicates records by gene and PMID, records exact queries and retrieval dates, and writes a structured literature corpus for deterministic feature building and downstream LLM-based interpretation.
   Code: `template_code/pubmed_literature_retrieval.R`
10. Drug and Modality Analysis
   Summarizes ChEMBL druggability and modality evidence for each validated cancer target. It evaluates active compounds, potency, assay confidence, clinical phase, observed therapeutic modalities, and compatibility with the target mechanism, then writes tractability features for downstream deterministic scoring.
   Code: `template_code/drug_and_modality_analysis.R`
11. Prepare Literature Extraction Packet
   Prepares a compact, deterministic PubMed evidence packet for LLM-based paper-level extraction. It selects a limited number of relevant records per target, preserves PMID and query provenance, writes full audit outputs, and creates a flat LLM-friendly TSV so the research node can extract structured labels without doing PubMed searches or scoring.
   Code: `template_code/prepare_literature_extraction_packet.R`
12. Confirm Cell-surface Accessibility
   Confirms whether targets with possible antibody, ADC, bispecific, or CAR-T relevance have evidence for cell-surface accessibility. It combines Open Targets tractability, drug/modality annotations, subcellular localization, protein-evidence availability, and ADC internalization evidence, then writes structured feature values and flags for downstream eligibility and safety gating.
   Code: `template_code/confirm_cell_surface_accessibility.R`
13. Literature Evidence Extraction
   Extracts structured evidence labels from the PubMed records selected by the upstream packet-preparation node. The node only interprets retrieved titles and abstracts, preserves PMID-level traceability, marks missing information as not_stated, and does not calculate scores, change ranks, retrieve new papers, or make prioritization decisions.
14. Assess Tumour Cell-surface Coverage
   Estimates whether cell-surface-accessible targets are expressed or genomically supported in a sufficient fraction of tumour samples for antibody, ADC, bispecific, or CAR-T-like modalities. It combines the cell-surface accessibility record with tumour expression coverage, tumour-vs-normal RNA contrast, and TCGA/GDC patient-level evidence. The node writes target-level tumour coverage records, branch-specific feature rows, issues, provenance, and an HTML report for downstream feature integration.
   Code: `template_code/assess_tumour_cell_surface_coverage.R`
15. Validate Literature Evidence Labels
   Validates the structured literature interpretation produced by the research node. It checks that interpreted genes match the prepared literature packet, removes hallucinated genes, fills missing genes with manual-review fallback rows, verifies PMID references against the selected PubMed records, preserves deterministic rank and score values from the packet, and writes a clean interpretation table for target cards and final reporting.
   Code: `template_code/validate_literature_evidence_labels.R`
16. Assess Cell-surface Normal-cell Risk
   Applies stricter normal-cell safety assessment for cell-surface-directed modalities. It evaluates critical normal tissue RNA, protein detection, missing cell-type/immune-cell evidence, and modality class. For ADC, bispecific, and CAR-T-like candidates, meaningful critical normal expression is flagged as a hard-stop or review-level concern for downstream eligibility gates.
   Code: `template_code/assess_cell_surface_normal_cell_risk.R`
17. Build Literature Evidence Features
   Builds deterministic literature evidence features from the programmatic PubMed retrieval output. It summarizes query-family support, selected record counts, clinical/functional/safety/resistance themes, and PMID-level provenance into traceable feature rows for downstream target-evidence integration.
   Code: `template_code/build_literature_evidence_features.R`
18. Integrate Target Evidence Features
   Merges all deterministic evidence features for each candidate target into a single target-level table. It combines target metadata with Open Targets, DepMap, TCGA/GDC, tumour-normal RNA, normal tissue/protein safety, ChEMBL, and programmatic literature features, then writes an integrated feature matrix for eligibility filtering and deterministic scoring.
   Code: `template_code/integrate_target_evidence_features.R`
19. Apply Eligibility and Safety Gates
   Applies predefined eligibility and safety gates before target scoring. It flags invalid identifiers, mechanism-incompatible targets, tumor suppressors proposed for direct inhibition, broad critical-tissue liabilities, common-essential dependencies, weak data coverage, missing safety evidence, and modality concerns. Hard-excluded targets are removed from the scoring cohort; review-required targets remain scoreable with explicit warnings.
   Code: `template_code/apply_eligibility_and_safety_gates.R`
20. Calculate Deterministic Scores
   Calculates deterministic target-prioritization scores for all targets that passed hard eligibility gates. It combines dependency evidence, tumour selectivity and normal-tissue safety, patient genomics, tractability, clinical precedent, and literature-derived evidence using the configured scoring weights. It writes ranked target tables, score components, risk-adjusted scores, and an HTML scoring report.
   Code: `template_code/calculate_deterministic_scores.R`
21. Assess Confidence
   calculates confidence separately from target attractiveness, using data completeness, sample adequacy, cross-dataset agreement, and literature reproducibility. It then produces the final confidence-aware ranking using eligibility category first, then total score, confidence, and patient coverage.
   Code: `template_code/assess_confidence.R`
22. Add Scoring Changelog
   Creates and validates the scoring changelog. It records scoring-rule fingerprints, compares the current scoring state with prior accepted fingerprints, flags undocumented scoring changes, and writes changelog audit outputs for final reporting.
   Code: `template_code/add_scoring_changelog.R`
23. Benchmark Known and Poor Targets
   Evaluates the ranked target-prioritization output against a predefined benchmark set containing established targets, investigational targets, safety-liability targets, common-essential genes, and poor targets. Benchmark labels are used only for calibration checks and never for scoring. The node verifies that benchmark genes are represented, established targets behave plausibly, safety-liability targets are flagged or gated, poor/common-essential targets are not cleanly prioritized, and every benchmark result remains traceable to score and flag outputs.
   Code: `template_code/benchmark_known_and_poor_targets.R`
24. Prepare Literature Interpretation Packet
   Prepares a compact PubMed literature packet for LLM interpretation of the scored target set. It reads the final deterministic score table and PubMed literature records, selects a limited number of representative papers for top reviewable targets, and writes JSON/TSV packets plus research-node instructions. This node does not calculate scores, change ranks, or affect eligibility.
   Code: `template_code/prepare_literature_interpretation_packet.R`
25. Literature Evidence Synthesis
   Synthesizes the compact literature packet prepared from retrieved PubMed records into one gene-level, PMID-traceable interpretation row per selected target. It uses only the supplied JSON packet, preserves the provided gene list, rank, score, eligibility, confidence, and modality fields exactly, and does not search PubMed, calculate scores, or rank genes.
26. Validate Literature Synthesis
   Validates the literature synthesis output against the prepared interpretation packet. It enforces one row per expected gene, preserves deterministic rank/score/context fields from the packet, checks PMID traceability, records validation issues, and writes the validated table for target cards and reporting.
   Code: `template_code/validate_literature_synthesis.R`
27. Generate Target Cards
   Generates one HTML summary card per target gene by collecting deterministic scores, confidence assessment, benchmark status, safety gates, score components, and literature evidence. It also writes a target-card index, manifest, summary table, and JSON summary for the final report.
   Code: `template_code/generate_target_cards.R`
28. Plot Target Prioritization Results
   Creates summary plots for the cancer target-prioritization workflow. It visualizes ranked target scores, deterministic score components, eligibility categories, confidence, benchmark classes, modality assignments, patient coverage, and literature-review status. It writes plot files, a plot manifest, and an HTML report for the final workflow report.
   Code: `template_code/plot_target_prioritization_results.R`
29. Final Cancer Target Prioritization Report
   Collects the final outputs of the cancer drug target prioritization workflow into a single report folder. It copies the required machine-readable result files, records provenance for evidence sources, scoring steps, and scoring changelog fingerprints, checks that the final target score table has the expected columns, and writes a browsable HTML report plus an output manifest.
   Code: `template_code/final_cancer_target_prioritization_report.R`
30. Add Expected-output Fixtures
   Creates frozen expected-output fixtures for regression testing. It audits the current final workflow outputs, creates missing baseline fixtures under tests/expected/, compares current outputs against existing fixtures by checksum, and writes fixture audit reports without creating a node-specific root folder.
   Code: `template_code/add_expected_output_fixtures.R`
31. Run Workflow Validation Tests
   Runs reproducibility, scoring, benchmark, and provenance tests. It compares current outputs against tests/expected/, checks that scores are reconstructable from components and raw feature provenance, and reports PASS/WARNING/FAIL.
   Code: `template_code/run_workflow_validation_tests.R`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt`
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Auto-generated recipe. Review and edit as needed.

## Maintainers & Attribution
* **Created by:** Dr. Francesco Santini (Max Delbrück Center, Berlin)
* **Maintained by:** Akalin Lab team
