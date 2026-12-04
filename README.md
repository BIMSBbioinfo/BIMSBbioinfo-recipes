# BIMSBbioinfo-recipes

Analysis recipes for Rolv, the research companion developed in the Akalin lab, written and maintained by the bioinformatics group at the BIMSB (Max Delbrück Center, Berlin).

A recipe is a reproducible analysis written as a graph of nodes. Every node has its own code and a description, the inputs are collected in a single Data Input node, and the software each recipe needs is listed in its `env/` files. A user can describe a task in Rolv's chat, and the agent suggests the recipes that match it.

## Recipes

28 recipes. Each folder is one recipe, in the format that Rolv exports.

| Recipe | Steps |
| --- | --- |
| [BED Annotator](bed-annotator/) | 6 |
| [BSseq FASTQ](bsseq-fastq/) | 19 |
| [Cancer Drug Target Prioritization](cancer-drug-target-prioritization/) | 31 |
| [Compound-library Characterization and Selection](compound-library-characterization-and-selection/) | 13 |
| [Compound Similarity and Analog Discovery](compound-similarity-and-analog-discovery/) | 19 |
| [CRISPR Screen Counts](crispr-screen-counts/) | 10 |
| [CRISPR Screen FASTQ](crispr-screen-fastq/) | 15 |
| [Gene-set Overrepresentation Analysis](gene-set-overrepresentation-analysis/) | 11 |
| [Germline VCF Annotation](germline-vcf-annotation/) | 13 |
| [Long-read Counts](long-read-counts/) | 13 |
| [Long-read FASTQ](long-read-fastq/) | 20 |
| [Multi-pocket docking with PocketVina](multi-pocket-docking-with-pocketvina/) | 11 |
| [PiGx RNAseq from count matrix](pigx-rnaseq-from-count-matrix/) | 6 |
| [PiGx RNAseq from FASTQ](pigx-rnaseq-from-fastq/) | 18 |
| [Protein Expression Quantification](protein-expression-quantification/) | 10 |
| [Riboseq](riboseq/) | 26 |
| [RIPseq Counts](ripseq-counts/) | 10 |
| [RIPseq FASTQ](ripseq-fastq/) | 20 |
| [RNAseq from count matrix](rnaseq-from-count-matrix/) | 6 |
| [RNAseq from FASTQ](rnaseq-from-fastq/) | 13 |
| [SARS-CoV-2 Wastewater Surveillance FASTQ](sars-cov-2-wastewater-surveillance-fastq/) | 20 |
| [SmallRNAseq](smallrnaseq/) | 21 |
| [Somatic Cancer VCF Annotation](somatic-cancer-vcf-annotation/) | 14 |
| [Structural VCF Annotation](structural-vcf-annotation/) | 14 |
| [Target ChEMBL Lookup and Analog Discovery](target-chembl-lookup-and-analog-discovery/) | 7 |
| [Target-to-compound Identification](target-to-compound-identification/) | 15 |
| [Transcription-factor and Pathway-activity Inference](transcription-factor-and-pathway-activity-inference/) | 16 |
| [VCF Annotation](vcf-annotation/) | 11 |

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
