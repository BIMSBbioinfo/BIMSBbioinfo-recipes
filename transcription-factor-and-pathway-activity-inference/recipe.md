---
id: transcription-factor-and-pathway-activity-inference
cloud_id: r6zFgTmMfL8SLQzRJ3Cj
name: Transcription-factor and Pathway-activity Inference
version: 2
type: user
---

# Transcription-factor and Pathway-activity Inference

## What this recipe does
This recipe's main aim is Transcription-factor and Pathway-activity Inference. Validates the signed gene-statistic table, species/settings, network-source configuration, contrast table, and optional expression matrix/sample metadata. It checks required columns, numeric signed statistics, duplicate or unresolved gene symbols, network settings, and expression/sample alignment. It writes validated copies for downstream nodes and stops only on true schema or file errors. Prepares the signed gene-level statistic table for regulator and pathway activity inference. It reads the validated input tables, applies the configured column mapping, removes unusable rows, resolves duplicate gene/contrast rows according to policy, selects the primary signed activity statistic, and writes one clean row per gene per contrast. This node does not retrieve networks and does not infer activities. Prepares the optional sample-level expression branch. It reads the validated expression matrix, sample metadata, contrasts, and parameters; checks sample alignment; removes unusable expression rows; resolves duplicate genes; writes an analysis-ready expression matrix and matching metadata. If expression inputs are absent, it writes a skipped summary rather than failing the core signed-statistic workflow. Collects the inferred TF/pathway activity outputs into a final report. It checks required result tables, links plots, writes machine-readable manifests, summarizes top regulators/pathways, coverage, sample-level activity, review flags, and keeps the caveat explicit that these are inferred activities rather than direct measurements or proof of causality.

## Steps
1. Data Input
   Collects the signed gene-statistic table, species/network configuration, optional expression matrix, sample metadata, contrast definition, and activity-inference parameters for transcription-factor and pathway-activity inference. The workflow uses these inputs to resolve genes, retrieve TF/pathway networks, match measured genes to network targets, compute inferred regulator/pathway activity scores, and report coverage and supporting genes. These activities are inferred from expression patterns, not direct measurements or proof of causality.
2. Validate Activity-inference Inputs
   Validates the signed gene-statistic table, species/settings, network-source configuration, contrast table, and optional expression matrix/sample metadata. It checks required columns, numeric signed statistics, duplicate or unresolved gene symbols, network settings, and expression/sample alignment. It writes validated copies for downstream nodes and stops only on true schema or file errors.
   Code: `template_code/validate_activity_inference_inputs.R`
3. Prepare Signed Gene Statistics
   Prepares the signed gene-level statistic table for regulator and pathway activity inference. It reads the validated input tables, applies the configured column mapping, removes unusable rows, resolves duplicate gene/contrast rows according to policy, selects the primary signed activity statistic, and writes one clean row per gene per contrast. This node does not retrieve networks and does not infer activities.
   Code: `template_code/prepare_signed_gene_statistics.R`
4. Prepare Optional Expression Matrix
   Prepares the optional sample-level expression branch. It reads the validated expression matrix, sample metadata, contrasts, and parameters; checks sample alignment; removes unusable expression rows; resolves duplicate genes; writes an analysis-ready expression matrix and matching metadata. If expression inputs are absent, it writes a skipped summary rather than failing the core signed-statistic workflow.
   Code: `template_code/prepare_optional_expression_matrix.R`
5. Resolve Gene Identifiers
   Normalizes gene identifiers from the prepared signed-statistic table and optional expression matrix. It creates a unified gene universe, applies conservative alias handling for known naming edge cases, flags symbols likely to have poor network coverage, checks consistency between signed statistics and expression data, and writes resolved gene tables for downstream network matching.
   Code: `template_code/resolve_gene_identifiers.R`
6. Retrieve TF Target Networks
   Retrieves the transcription-factor target network configured in network_sources.tsv, currently CollecTRI for human TF-target inference. It uses decoupleR or OmnipathR when available, with a direct OmniPath web-service fallback. It writes the full TF-target network, the subset matching measured genes, regulator coverage candidates, retrieval audit files, and a short HTML report.
   Code: `template_code/retrieve_tf_target_networks.R`
7. Retrieve Pathway Response Signatures
   Retrieves pathway-response signatures for pathway activity inference, currently PROGENy. It uses the configured source in network_sources.tsv, loads pathway-gene weights through decoupleR, the R progeny package, or the official PROGENy model file fallback, then writes the full signature table, measured-gene subset, pathway coverage candidates, retrieval audit, and report.
   Code: `template_code/retrieve_pathway_response_signatures.R`
8. Match Genes to Networks
   Matches the prepared signed gene statistics to the retrieved TF-target and pathway-response networks. It creates target-level matched feature tables, reports network coverage per regulator/pathway, and lists measured genes that are not represented in either network. This node does not infer activity scores yet.
   Code: `template_code/match_genes_to_networks.R`
9. Infer Sample-level Activities
   Infers per-sample TF and pathway activity scores from the prepared expression matrix and the matched network target features. It uses only regulators/pathways that passed coverage gates, then compares inferred activity between sample groups when metadata and contrasts are available. These are inferred activities from expression patterns, not direct measurements or causal proof.
   Code: `template_code/infer_sample_level_activities.R`
10. Check Regulator and Pathway Coverage
   Checks whether each TF or pathway has enough measured target genes to support activity inference. It reads the matched network-feature tables, applies the configured minimum target-count thresholds, writes coverage gates for downstream inference nodes, and reports low-coverage regulators/pathways and unmatched measured genes. It does not infer activity scores.
   Code: `template_code/check_regulator_and_pathway_coverage.R`
11. Infer TF Activities
   Infers transcription-factor activity from matched TF-target edges and signed gene statistics. It uses only regulators that passed the coverage gate, collapses duplicate regulator-target edges, computes deterministic weighted activity scores, adjusted p-values, direction calls, confidence labels, and top supporting genes. These are inferred activities, not direct TF measurements or causal proof.
   Code: `template_code/infer_tf_activities.R`
12. Infer Pathway Activities
   Infers pathway activity from matched PROGENy pathway-response signatures and signed gene statistics. It uses only pathways that passed the coverage gate, computes deterministic weighted activity scores, adjusted p-values, direction calls, confidence labels, and top supporting genes. These are inferred pathway activities, not direct pathway measurements or causal proof.
   Code: `template_code/infer_pathway_activities.R`
13. Summarize Regulator Evidence
   Combines TF activity scores, pathway activity scores, sample-level activity contrasts, coverage gates, and supporting target genes into final evidence-summary tables. It ranks inferred regulators/pathways for reporting, records caveats, and writes review queues for weak or low-confidence calls. It does not retrieve new data and does not use LLM interpretation.
   Code: `template_code/summarize_regulator_evidence.R`
14. Plot Activity Results
   Creates plots for inferred TF and pathway activity results. It visualizes top activity scores, TF/pathway rankings, activity-call counts, confidence classes, coverage, sample-level activity differences, measured target support, and manual-review categories. It writes plot files, a manifest, a summary table, and an HTML plot index.
   Code: `template_code/plot_activity_results.R`
15. Final TF and Pathway Activity Report
   Collects the inferred TF/pathway activity outputs into a final report. It checks required result tables, links plots, writes machine-readable manifests, summarizes top regulators/pathways, coverage, sample-level activity, review flags, and keeps the caveat explicit that these are inferred activities rather than direct measurements or proof of causality.
   Code: `template_code/final_tf_and_pathway_activity_report.R`
16. Data Output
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
