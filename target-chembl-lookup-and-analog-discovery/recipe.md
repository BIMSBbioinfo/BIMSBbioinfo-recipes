---
id: target-chembl-lookup-and-analog-discovery
cloud_id: qflvY6sXVXj5B8W2xB7z
name: Target ChEMBL Lookup and Analog Discovery
version: 2
type: user
---

# Target ChEMBL Lookup and Analog Discovery

## What this recipe does
This recipe's main aim is Target ChEMBL Lookup and Analog Discovery. Validate the input parameters and write the target-ranking and analog-search configuration files used by the downstream ChEMBL and PubChem analysis scripts. Rank protein-target compounds from ChEMBL activity data, collapse duplicate parent structures, estimate mechanism and selectivity evidence, resolve PubChem identifiers for the top ranked compounds, and write ranked compound tables, structure previews, target metadata, summary statistics, and potency distribution plots. Discover structurally similar compounds for the selected query compound, rank candidates by RDKit Morgan fingerprint Tanimoto similarity, annotate basic compound properties and known bioactivity when available, and write analog tables, query metadata, structure previews, summary statistics, and similarity distribution plots. Compile the ranked target compounds, structural analogs, PubChem safety annotations, JSON summaries, and generated figures into a generic output report and artifact ledger.

## Steps
1. Data Input
   Define the protein target or compound query, plus ChEMBL activity filters, analog-search limits, and PubChem safety annotation settings.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Parameters
   Validate the input parameters and write the target-ranking and analog-search configuration files used by the downstream ChEMBL and PubChem analysis scripts.
   Code: `template_code/validate_parameters.py`
4. Rank Target Compounds
   Rank protein-target compounds from ChEMBL activity data, collapse duplicate parent structures, estimate mechanism and selectivity evidence, resolve PubChem identifiers for the top ranked compounds, and write ranked compound tables, structure previews, target metadata, summary statistics, and potency distribution plots.
   Code: `template_code/rank_target_compounds.py`
5. Discover Structural Analogs
   Discover structurally similar compounds for the selected query compound, rank candidates by RDKit Morgan fingerprint Tanimoto similarity, annotate basic compound properties and known bioactivity when available, and write analog tables, query metadata, structure previews, summary statistics, and similarity distribution plots.
   Code: `template_code/discover_structural_analogs.py`
6. Fetch PubChem Safety
   Fetch PubChem safety and toxicity annotations for the ranked target compounds and discovered analogs, summarize available LCSS/GHS/toxicity information, and write safety tables, JSON records, status counts, and a node manifest.
   Code: `template_code/fetch_pubchem_safety.py`
7. Compile Output Report
   Compile the ranked target compounds, structural analogs, PubChem safety annotations, JSON summaries, and generated figures into a generic output report and artifact ledger.
   Code: `template_code/compile_output_report.py`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.

## Maintainers & Attribution
* **Created by:** Dr. Francesco Santini (Max Delbrück Center, Berlin) from code written by Ahmet Sarıgün
* **Maintained by:** Akalin Lab team

