---
id: compound-similarity-and-analog-discovery
cloud_id: K8AUYvfCpQmDLxXuWpiI
name: Compound Similarity and Analog Discovery
version: 2
type: user
---

# Compound Similarity and Analog Discovery

## What this recipe does
Analysis pipeline for Compound Similarity and Analog Discovery. Finds structural analogs for one query compound from a SMILES string, PubChem CID, or ChEMBL ID. It resolves and standardizes the query structure, searches PubChem and ChEMBL for similar or related compounds, retrieves available properties and bioactivity annotations, recalculates local RDKit fingerprints and similarity scores, ranks and clusters analogs, and writes tables, plots, provenance, and a final report.

## Steps
1. Data Input
   Defines the query compound and analysis settings for compound similarity and analog discovery. The workflow starts from one SMILES, PubChem CID, or ChEMBL ID, resolves and standardizes the query structure, searches PubChem/ChEMBL for analogs, recomputes local RDKit similarity scores, retrieves available bioactivity annotations, ranks analogs, clusters chemical space, and writes final tables/plots/reports.
2. Validate Query Compound Input
   Validates the analog-discovery input files and parameters before structure resolution or public database searching. It checks that exactly one query compound is provided, verifies the declared input type, confirms that at least one usable SMILES/PubChem/ChEMBL identifier is available, validates similarity thresholds and fingerprint settings, checks bioactivity/ranking-rule tables, and writes cleaned input files plus an audit report.
   Code: `template_code/validate_query_compound_input.R`
3. Resolve Query Structure
   Resolves the query compound structure before analog searching. It reads the validated query compound, prefers the provided SMILES when available, otherwise fetches a structure from PubChem CID or ChEMBL ID, validates the resolved SMILES with RDKit, retrieves basic database annotations when possible, and writes a traceable query-structure record plus fetch audit and report.
   Code: `template_code/resolve_query_structure.py`
4. Standardize Query Structure
   Standardizes the resolved query compound with RDKit. It keeps the original resolved SMILES for traceability, optionally keeps the largest fragment, neutralizes charges where supported, generates canonical/isomeric/non-isomeric SMILES plus InChI/InChIKey identifiers, and writes the standardized query record used by downstream analog search and local fingerprinting.
   Code: `template_code/standardize_query_structure.py`
5. Search ChEMBL Similar Analogs
   Searches ChEMBL for compounds similar to the standardized query structure. It uses the recorded public similarity threshold, calls the ChEMBL similarity endpoint, handles pagination up to the configured candidate limit, removes/marks exact query self-matches, and writes a traceable candidate table plus raw-page cache, fetch audit, summary, and HTML report. Local RDKit similarity is not calculated here; that happens later so all sources are compared with the same fingerprint method.
   Code: `template_code/search_chembl_similar_analogs.py`
6. Search PubChem Similar Analogs
   Searches PubChem for 2D-similar analogs of the standardized query compound. It uses PubChem PUG-REST fastsimilarity_2d, prefers query PubChem CID when available, falls back to SMILES, retrieves available structure/property annotations, separates query self-matches, and records the PubChem threshold because PubChem does not provide a reusable local RDKit similarity score. Local RDKit similarity is recomputed later for final ranking.
   Code: `template_code/search_pubchem_similar_analogs.py`
7. Search ChEMBL Substructure Analogs
   Searches ChEMBL for compounds containing the standardized query as a substructure. It uses the ChEMBL substructure endpoint, handles pagination up to the configured candidate limit, separates exact query self-matches, and writes candidate, self-match, fetch-audit, summary, and report files. This node records retrieval evidence only; final similarity and ranking are recomputed downstream with local RDKit fingerprints.
   Code: `template_code/search_chembl_substructure_analogs.py`
8. Calculate Query Fingerprint
   Calculates the recorded RDKit fingerprint for the standardized query compound. It uses the fingerprint method and parameters validated in the input node, writes the query fingerprint bit vector, stores the active bit positions, and records the RDKit version so downstream similarity scores are reproducible.
   Code: `template_code/calculate_query_fingerprint.py`
9. Merge and Deduplicate Analog Candidates
   Merges analog candidates from ChEMBL similarity, PubChem similarity, and ChEMBL substructure searches. It removes query self-matches, deduplicates candidates by available InChIKey first and external IDs second, preserves all source evidence, records which sources found each analog, applies the configured total-candidate cap, and writes the unified analog candidate table for downstream structure standardization and local RDKit scoring.
   Code: `template_code/merge_and_deduplicate_analog_candidates.py`
10. Resolve and Standardize Analog Structures
   Resolves and standardizes all merged analog candidate structures with RDKit. It uses the candidate SMILES already retrieved from ChEMBL/PubChem, falls back to public IDs only when needed, keeps the largest fragment, neutralizes charges where configured, generates canonical SMILES/InChIKeys, computes core properties, removes exact query self-matches after standardization, and writes the chemistry-ready analog table for local fingerprinting and similarity scoring.
   Code: `template_code/resolve_and_standardize_analog_structures.py`
11. Retrieve Analog Properties and Bioactivities
   Retrieves ChEMBL molecule annotations, mechanisms, and measured bioactivity records for standardized analogs that have ChEMBL IDs. PubChem-only analogs are retained with RDKit-derived structure/property fields but marked as having no ChEMBL activity source. This node annotates evidence only; it does not compute local similarity, cluster, select, or rank analogs.
   Code: `template_code/retrieve_analog_properties_and_bioactivities.py`
12. Calculate Analog Fingerprints
   Calculates RDKit fingerprints for every standardized non-query analog using the same recorded method and parameters as the query compound. It writes one fingerprint row per analog plus active-bit rows, preserves bioactivity/property annotations, and records the RDKit version for reproducible local similarity scoring.
   Code: `template_code/calculate_analog_fingerprints.py`
13. Compute Local Similarity Scores
   Computes local query-to-analog similarity using the RDKit fingerprint bitstrings generated upstream. It checks that query and analog fingerprints use the same method, radius, bit length, and chirality setting, then calculates Tanimoto, Dice, Cosine similarity, distance, shared bits, and threshold-pass flags. It does not apply the final ranking rule yet.
   Code: `template_code/compute_local_similarity_scores.py`
14. Apply Similarity Thresholds and Rank Analogs
   Applies the validated local RDKit similarity threshold, computes redundancy against other passing analogs, then ranks analogs with the configured deterministic ranking rules. The rank is transparent: each component keeps its raw value, normalized value, weight, and weighted contribution. This node ranks candidates for review; it does not cluster or make plots.
   Code: `template_code/apply_similarity_thresholds_and_rank_analogs.py`
15. Cluster Analog Chemical Space
   Clusters ranked analogs by local RDKit fingerprint similarity. It uses the same fingerprint bitstrings already used for query-to-analog similarity, groups structurally similar ranked analogs, assigns cluster IDs, chooses a top-ranked representative and a medoid for each cluster, and writes cluster-level summaries for downstream evidence summarization and plotting.
   Code: `template_code/cluster_analog_chemical_space.py`
16. Summarize Analog Evidence
   Summarizes the ranked and clustered analog results into review-ready tables. It selects top ranked analogs and cluster representatives, reports similarity, source support, structure/properties, ChEMBL activity evidence, mechanisms, and key review flags. This node produces the main analog table consumed by plots and the final report.
   Code: `template_code/summarize_analog_evidence.py`
17. Plot Analog Discovery Results
   Creates visual summaries of the analog discovery results: ranked analog scores, local similarity, chemical-space clusters, property distributions, source support, and ChEMBL activity coverage. It uses only processed workflow tables and writes plot files, a manifest, summary metrics, and an HTML plot index.
   Code: `template_code/plot_analog_discovery_results.R`
18. Final Analog Discovery Report
   Collects the analog discovery workflow outputs into a final report. It exports the main review-ready CSV files, links plots, records provenance and checksums, summarizes query structure, ranked analogs, clusters, activity evidence, and writes outputs/report.html.
   Code: `template_code/final_analog_discovery_report.R`
19. Data Output
   This will be automatically populated as the workflow runs.

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.
