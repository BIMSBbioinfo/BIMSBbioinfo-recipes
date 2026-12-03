---
id: compound-library-characterization-and-selection
cloud_id: 2pK4JQAroyUW7SqjjQ6t
name: Compound-library Characterization and Selection
version: 2
type: user
---

# Compound-library Characterization and Selection

## What this recipe does
Analysis pipeline for Compound-library Characterization and Selection. Starts from a compound library supplied as SMILES, SDF, compound IDs, or a defined public-library query. It validates compound inputs, retrieves missing structures and properties when possible, standardizes and deduplicates molecules, calculates descriptors and fingerprints, applies optional property or rule-based constraints, computes chemical similarity, clusters chemical space, selects a diverse representative subset, generates characterization plots, and writes a final report with the selected compounds and selection rationale.

## Steps
1. Data Input
   Collects compound-library inputs and selection settings for diversity-based compound selection. The node accepts a user compound inventory or a public-library query, compound identifier columns, SMILES/database-ID fields, desired subset size, descriptor/fingerprint settings, property constraints, substructure filters, and inventory metadata needed for downstream structure retrieval, standardization, descriptor calculation, clustering, representative selection, plotting, and final reporting.
2. Vsalidate Compound Library Inputs
   Validates compound-library characterization inputs before structure retrieval and descriptor calculation. It checks the selected input mode, compound inventory or public-query file, required compound identifier columns, structure identifier availability, inventory metadata, selection parameters, property constraints, and substructure-filter definitions. It writes validated input copies, effective parameter settings, row-level validation flags, issue reports, and an HTML validation summary for downstream nodes.
   Code: `template_code/vsalidate_compound_library_inputs.R`
3. Resolve Missing Structures and Properties
   Resolves compound structures and available basic properties for the validated compound library. It reads the validated compound table, uses user-provided SMILES first, fetches missing structures from PubChem or ChEMBL when identifiers are available, records all fetch attempts, validates resolved SMILES with RDKit when available, calculates basic molecular properties, and writes resolved structure/property tables plus audit reports for downstream standardization and descriptor calculation.
   Code: `template_code/resolve_missing_structures_and_properties.py`
4. Standardize and Deduplicate Compounds
   Standardizes the resolved SMILES with RDKit, removes salts/counterions by keeping the largest fragment, neutralizes where possible, generates canonical SMILES and InChIKey identifiers, then marks exact duplicate structures and keeps one representative per duplicate group. It preserves inventory metadata, does not fetch new public data, and writes standardized, deduplicated, duplicate-audit, summary, and HTML report files into the project folders.
   Code: `template_code/standardize_and_deduplicate_compounds.py`
5. Calculate Molecular Descriptors
   Calculates RDKit molecular descriptors for each deduplicated compound. It reads the standardized compound library, parses the standardized SMILES, computes physicochemical and drug-likeness descriptors, adds Lipinski-style flags, preserves inventory status, and writes descriptor tables for downstream constraint filtering, clustering, selection, and plotting.
   Code: `template_code/calculate_molecular_descriptors.py`
6. Calculate Fingerprints
   Applies the configured inventory, descriptor, and substructure-selection constraints to the deduplicated compound library. It keeps one row per compound, records pass/fail status for every constraint, writes a constraint-ready eligible library, and preserves excluded compounds with explicit reasons so the final selection is auditable.
   Code: `template_code/calculate_fingerprints.py`
7. Apply Optional Selection Constraints
   Calculates RDKit Morgan fingerprints for each descriptor-ready compound. It reads the molecular descriptor table, parses the standardized descriptor SMILES, generates reproducible bit-vector fingerprints, stores both compact on-bit indices and a full binary matrix, and writes a manifest describing the fingerprint method used downstream for similarity, clustering, and diversity selection.
   Code: `template_code/apply_optional_selection_constraints.py`
8. Compute Similarity Matrix
   Computes pairwise chemical similarity for the constraint-passing compounds. It joins the eligible library to the fingerprint matrix, calculates Tanimoto similarity and distance for every compound pair, writes both long-format pair tables and square matrices, and records nearest-neighbor diversity diagnostics for clustering and representative selection.
   Code: `template_code/compute_similarity_matrix.py`
9. Cluster Chemical Space
   Clusters the constraint-passing compounds using the saved Tanimoto distance matrix. It performs deterministic agglomerative clustering, chooses a cluster count based on the desired subset size, assigns each compound to a chemical-space cluster, identifies medoids, summarizes cluster size and diversity, and writes cluster tables for representative selection and plotting.
   Code: `template_code/cluster_chemical_space.py`
10. Select Diverse Representatives
   Selects the requested diverse subset from the clustered, constraint-passing compounds. It first chooses one representative per cluster, favoring medoids and inventory-usable compounds, then fills any remaining slots using a max-min diversity rule based on Tanimoto distance. It writes the selected subset, selection rationale, non-selected candidates, and a manifest for plotting and final reporting.
   Code: `template_code/select_diverse_representatives.py`
11. Plot Library Characterization Results
   Creates plots and visual summaries for the compound-library characterization workflow. It visualizes descriptor distributions, pass/fail constraints, pairwise similarity, nearest-neighbor similarity, cluster sizes, selected subset coverage, and selected-versus-candidate chemical properties. It writes PNG plots, a plot manifest, and an HTML plot report for the final report node.
   Code: `template_code/plot_library_characterization_results.R`
12. Final Compound Library Report
   Collects the workflow outputs into a final compound-library report. It checks that the required cleaned library, descriptors, fingerprints, constraints, similarity, clustering, selected subset, rationale, and plots exist; copies the most important machine-readable files to final output names; writes a manifest and provenance summary; and builds outputs/report.html as the browsable final result.
   Code: `template_code/final_compound_library_report.R`
13. Data Output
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
