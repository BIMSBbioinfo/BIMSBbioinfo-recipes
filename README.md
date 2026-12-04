# BIMSBbioinfo-recipes

Analysis recipes for Rolv, the research companion developed in the Akalin lab, written and maintained by the bioinformatics group at the BIMSB (Max Delbrück Center, Berlin).

A recipe is a reproducible analysis written as a graph of nodes. Every node has its own code and a description, the inputs are collected in a single Data Input node, and the software each recipe needs is listed in its `env/` files. Each folder of this repository is one recipe, in the format that Rolv exports. A user can describe a task in Rolv's chat, and the agent suggests the recipes that match it.

## What is in a recipe folder

| File | Content |
| --- | --- |
| `recipe.md` | The description of the recipe, its steps, and the scripts that implement them |
| `workflow.json` | The graph: the nodes, how they connect, and the Data Input variables |
| `template_code/` | One script per node |
| `env/python-requirements.txt`, `env/r-packages.txt` | Python and R packages that the nodes import |
| `env/system-tools.txt` | Command-line tools that the nodes call (for example aligners or Java) |
| `test_setup.R` | A script that writes small test data for the recipe, where one exists |
| `troubleshooting.md` | Known problems and how to solve them |

## Using a recipe

Describe the task in Rolv's chat, for example "Can you dock EGFR with osimertinib, gefitinib, erlotinib, lapatinib and afatinib?". The agent lists the matching recipes in the library, and you choose one and say where to run it.

How a recipe folder from this repository is loaded into the Rolv library is not described here yet; the maintainers will complete this section.

Most recipes run on a laptop. Some need more: the multi-pocket docking recipe docks on a GPU, so it needs an NVIDIA GPU machine that Rolv can reach over SSH, and Java 17 or newer on that machine. The requirements of each recipe are in its `env/` files and in its `recipe.md`.

## Updating a recipe

Export the recipe again from Rolv and replace its folder. Before committing, check that `template_code/` holds only the scripts that the graph uses. When a node is renamed or removed in Rolv, the old script can stay in an export, and the step list in `recipe.md` can still name it.

## Maintainers

Akalin Lab team, BIMSB, Max Delbrück Center for Molecular Medicine, Berlin.
