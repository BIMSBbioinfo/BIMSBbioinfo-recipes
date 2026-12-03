---
id: multi-pocket-docking-with-pocketvina
cloud_id: 7UfFF4gDT0rZwY6t8GJI
name: Multi-pocket docking with PocketVina
version: 3
type: user
---

# Multi-pocket docking with PocketVina

## What this recipe does
This recipe's main aim is Multi-pocket docking with PocketVina. Validates the proteins, molecules and species of the Data Input, recognizes each protein as a gene or protein name, a UniProt accession, a PDB ID or a structure file, and writes the configuration, the resolved parameters and the execution plan used by the other nodes. Finds the UniProt entry and the structure of each protein, either an experimental PDB structure or an AlphaFold model chosen automatically, or a PDB entry or structure file given by the user, and writes the structure files and a summary used by the next nodes. Resolves each molecule to a structure from drug names, PubChem or ChEMBL IDs, SMILES strings or the rows of a molecule file, checks the structures, and writes the table of molecules to dock. Assembles the final HTML report from the results of all earlier nodes: the setup, the proteins and molecules, the ranked results with their figures and contacts, and links to the 3D page and the tables.

## Steps
1. Data Input
   Collects the proteins and the molecules to dock, and the species of the proteins. Structure files and molecule files are referenced by file name.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate Parameters
   Validates the proteins, molecules and species of the Data Input, recognizes each protein as a gene or protein name, a UniProt accession, a PDB ID or a structure file, and writes the configuration, the resolved parameters and the execution plan used by the other nodes.
   Code: `template_code/validate_parameters.py`
4. Resolve Protein Structures
   Finds the UniProt entry and the structure of each protein, either an experimental PDB structure or an AlphaFold model chosen automatically, or a PDB entry or structure file given by the user, and writes the structure files and a summary used by the next nodes.
   Code: `template_code/resolve_protein_structures.py`
5. Resolve Molecules
   Resolves each molecule to a structure from drug names, PubChem or ChEMBL IDs, SMILES strings or the rows of a molecule file, checks the structures, and writes the table of molecules to dock.
   Code: `template_code/resolve_molecules.py`
6. Prepare Receptors
   Prepares the structure of each protein for docking: keeps the chain of the protein, removes waters, ligands and ions, rebuilds missing atoms and short gaps, adds hydrogens at the chosen pH, and stores the prepared receptors for the docking step.
   Code: `template_code/prepare_receptors.py`
7. Run Multi-Pocket Docking
   Docks every molecule into the best pockets of every protein on the GPU with PocketVina, checks the physical validity of the best pose of each pair with PoseBusters, and writes the ranked pairs, all poses and the best poses.
   Code: `template_code/run_multi_pocket_docking.py`
8. Rank Docking Results
   Ranks the molecules for each protein by predicted affinity, with ligand efficiency, the preferred pocket and the PoseBusters validity of the best pose, and writes the ranked tables.
   Code: `template_code/rank_docking_results.py`
9. Extract Residue Contacts
   Extracts the protein residues that are in contact with the best pose of each molecule, hydrogen bonds and hydrophobic contacts by distance, and writes the contact tables.
   Code: `template_code/extract_residue_contacts.py`
10. Generate Docking Plots
   Draws the docking results for each protein: the predicted affinity of every molecule, the best score in each pocket, ligand efficiency against score, and the residues in contact with each molecule.
   Code: `template_code/generate_docking_plots.py`
11. Compile Output Report
   Assembles the final HTML report from the results of all earlier nodes: the setup, the proteins and molecules, the ranked results with their figures and contacts, and links to the 3D page and the tables.
   Code: `template_code/compile_output_report.py`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt`
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.
