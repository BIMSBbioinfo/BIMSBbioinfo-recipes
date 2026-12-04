# BIMSBbioinfo-recipes

Analysis recipes for Rolv, the research companion developed in the Akalin lab, written and maintained by the bioinformatics group at the BIMSB (Max Delbrück Center, Berlin).

A recipe is a reproducible analysis written as a graph of nodes. Every node has its own code and a description, the inputs are collected in a single Data Input node, and the software each recipe needs is listed in its `env/` files. A user can describe a task in Rolv's chat, and the agent suggests the recipes that match it.

## Recipes

28 recipes. Each folder is one recipe, in the format that Rolv exports.

| Recipe | Inputs | Steps |
| --- | --- | --- |
| [BED Annotator](bed-annotator/) | `GENOME_ASSEMBLY`, `BED_FILE`, `CUSTOM_ANNOTATION_FILE` | 6 |
| [BSseq FASTQ](bsseq-fastq/) | `SAMPLE_SHEET`, `READS_DIR`, `GENOME_FASTA`, `GENE_ANNOTATION`, `CONTRASTS`, `GENE_SETS` | 19 |
| [Cancer Drug Target Prioritization](cancer-drug-target-prioritization/) | `GENE_LIST`, `CANCER_TYPE`, `TREATMENT_MODALITY`, `SCORING_CONFIG`, `CANCER_MAPPINGS`, `CRITICAL_TISSUES`, `MECHANISM_RULES`, `LITERATURE_EXTRACTION_SCHEMA`, `HGNC_REFERENCE`, `SOURCE_RELEASES`, `DEPMAP_CELL_METADATA`, `DEPMAP_GENE_EFFECT`, `DEPMAP_DEPENDENCY_PROBABILITY`, `DEPMAP_COMMON_ESSENTIALS`, `TCGA_GDC_PATIENT_GENOMICS`, `TUMOR_NORMAL_RNA`, `NORMAL_TISSUE_SAFETY`, `OPEN_TARGETS_EVIDENCE`, `CHEMBL_ACTIVITY`, `PUBMED_RETRIEVAL_QUERIES`, `PUBMED_LITERATURE_CACHE`, `BENCHMARK_TARGET_SET`, `EXPECTED_OUTPUTS_DIR`, `SCORING_CHANGELOG` | 31 |
| [Compound-library Characterization and Selection](compound-library-characterization-and-selection/) | `LIBRARY_INPUT_MODE`, `COMPOUND_LIBRARY_FILE`, `COMPOUND_ID_COLUMN`, `COMPOUND_NAME_COLUMN`, `SMILES_COLUMN`, `PUBCHEM_CID_COLUMN`, `CHEMBL_ID_COLUMN`, `INVENTORY_STATUS_COLUMN`, `SECTION_PARAMETERS_FILE`, `DESIRED_SUBSET_SIZE`, `SELECTION_CONSTRAINTS_FILE`, `SUBSTRUCTURE_FILTERS_FILE`, `PUBLIC_LIBRARY_QUERY_FILE` | 13 |
| [Compound Similarity and Analog Discovery](compound-similarity-and-analog-discovery/) | `QUERY_COMPOUND_FILE`, `ANALOG_SEARCH_PARAMETERS_FILE`, `BIOACTIVITY_FILTERS_FILE`, `ANALOG_RANKING_RULES_FILE`, `SIMILARITY_THRESHOLD`, `LOCAL_RDKIT_SIMILARITY_THRESHOLDS`, `MAX_ANALOGS_PER_SOURCE`, `MAX_TOTAL_ANALOG_CANDIDATES`, `FINGERPRINT_METHOD`, `FINGERPRINT_RADIUS`, `FINGERPRINT_USE_CHIRALITY` | 19 |
| [CRISPR Screen Counts](crispr-screen-counts/) | `COUNT_TABLE`, `LIBRARY_TABLE`, `SAMPLE_METADATA`, `CONTRASTS`, `NEGATIVE_CONTROLS`, `POSITIVE_CONTROLS`, `GENE_SETS`, `EXPECTED_HITS`, `MAGECK_METHOD`, `NORMALIZATION`, `FDR_THRESHOLD` | 10 |
| [CRISPR Screen FASTQ](crispr-screen-fastq/) | `FASTQ_MANIFEST`, `LIBRARY_TABLE`, `SAMPLE_METADATA`, `CONTRASTS`, `NEGATIVE_CONTROLS`, `POSITIVE_CONTROLS`, `GENE_SETS`, `EXPECTED_HITS`, `MAGECK_METHOD`, `NORMALIZATION`, `FDR_THRESHOLD`, `SGRNA_LENGTH`, `TRIM_5` | 15 |
| [Gene-set Overrepresentation Analysis](gene-set-overrepresentation-analysis/) | `SELECTED_GENES_FILE`, `BACKGROUND_GENES_FILE`, `SPECIES`, `GENE_ID_TYPE`, `SELECTED_GENE_COLUMN`, `BACKGROUND_GENE_COLUMN`, `GENE_SET_SOURCE`, `MSIGDB_COLLECTIONS`, `CUSTOM_GENE_SETS_GMT`, `MIN_GENE_SET_SIZE`, `MAX_GENE_SET_SIZE`, `MULTIPLE_TEST_METHOD`, `SIGNIFICANCE_FDR`, `TOP_TERMS_TO_PLOT`, `DE_RESULTS_FILE`, `DE_GENE_COLUMN`, `DE_SELECTION_RULE`, `DE_BACKGROUND_RULE` | 11 |
| [Germline VCF Annotation](germline-vcf-annotation/) | `VCF_FILE`, `SAMPLE_METADATA`, `PEDIGREE`, `PHENOTYPES`, `GENOME_FASTA`, `GENE_ANNOTATION`, `REGULATORY_REGIONS`, `POPULATION_FREQUENCIES`, `CLINICAL_VARIANTS`, `DISEASE_GENES`, `GENE_PANELS` | 13 |
| [Long-read Counts](long-read-counts/) | `ISOFORM_COUNTS`, `ISOFORM_ABUNDANCE`, `SAMPLE_METADATA`, `CONTRASTS`, `ISOFORM_ANNOTATION`, `ANNOTATION_GTF`, `TRANSCRIPT_FASTA`, `GENOME_FASTA`, `GENE_SETS`, `COUNT_TYPE` | 13 |
| [Long-read FASTQ](long-read-fastq/) | `SAMPLE_SHEET`, `READS_DIR`, `SAMPLE_METADATA`, `GENOME_FASTA`, `ANNOTATION_GTF`, `TRANSCRIPT_FASTA`, `ISOFORM_ANNOTATION`, `CONTRASTS`, `GENE_SETS`, `ALIGNER`, `PLATFORM`, `READ_TYPE` | 20 |
| [Multi-pocket docking with PocketVina](multi-pocket-docking-with-pocketvina/) | `PROTEINS`, `MOLECULES`, `SPECIES` | 11 |
| [PiGx RNAseq from count matrix](pigx-rnaseq-from-count-matrix/) | `COUNT_MATRIX`, `SAMPLE_SHEET`, `CONTRASTS`, `GTF`, `ORGANISM` | 6 |
| [PiGx RNAseq from FASTQ](pigx-rnaseq-from-fastq/) | `SAMPLE_SHEET`, `CONTRASTS`, `ALIGNER`, `GENOME_ASSEMBLY`, `GENOME_FASTA`, `GTF`, `CDNA_FASTA`, `ORGANISM` | 18 |
| [Protein Expression Quantification](protein-expression-quantification/) | `ABUNDANCE_MATRIX`, `SAMPLE_METADATA`, `CONTRASTS`, `PROTEIN_ANNOTATION`, `PROTEIN_SETS`, `NORMALIZATION_METHOD`, `IMPUTATION_METHOD`, `FDR_THRESHOLD`, `LOG2FC_THRESHOLD` | 10 |
| [Riboseq](riboseq/) | `RIBO_FASTQ_MANIFEST`, `RNASEQ_FASTQ_MANIFEST`, `SAMPLE_METADATA`, `CONTRASTS`, `GENOME_FASTA`, `ANNOTATION_GTF`, `TRANSCRIPT_FASTA`, `CONTAMINANT_FASTA`, `GENE_SETS`, `READ_LENGTH_MIN`, `READ_LENGTH_MAX`, `P_SITE_OFFSET`, `ADAPTER_SEQUENCE`, `ALIGNER` | 26 |
| [RIPseq Counts](ripseq-counts/) | `COUNT_MATRIX`, `SAMPLE_METADATA`, `GENE_ANNOTATION`, `GENE_SETS`, `NORMALIZATION`, `FDR_THRESHOLD`, `LOG2FC_THRESHOLD` | 10 |
| [RIPseq FASTQ](ripseq-fastq/) | `SAMPLE_SHEET`, `READS_DIR`, `GENOME_FASTA`, `ANNOTATION_GTF`, `CONTAMINANT_FASTA`, `CONTRASTS`, `GENE_ANNOTATION`, `GENE_SETS`, `MAPPER`, `STRANDEDNESS` | 20 |
| [RNAseq from count matrix](rnaseq-from-count-matrix/) | `COUNT_MATRIX`, `SAMPLE_SHEET`, `CONTRASTS`, `GTF` | 6 |
| [RNAseq from FASTQ](rnaseq-from-fastq/) | `SAMPLE_SHEET`, `CONTRASTS`, `ALIGNER`, `GENOME_ASSEMBLY`, `GENOME_FASTA`, `GTF` | 13 |
| [SARS-CoV-2 Wastewater Surveillance FASTQ](sars-cov-2-wastewater-surveillance-fastq/) | `SAMPLE_SHEET`, `READS_DIR`, `REFERENCE_FASTA`, `GENOME_ANNOTATION_GFF`, `ARTIC_PRIMER_BED`, `TRACKED_MUTATION_BED`, `SIGNATURE_MUTATIONS`, `LINEAGE_DEFINITIONS`, `TAXONOMY_MARKERS_FASTA` | 20 |
| [SmallRNAseq](smallrnaseq/) | `SAMPLE_SHEET`, `READS_DIR`, `MIRBASE_MATURE_FASTA`, `MIRBASE_SPECIES_PREFIX`, `CONTAMINANT_FASTA`, `GENOME_FASTA`, `GENOME_ANNOTATION_GTF`, `CONTRASTS`, `ADAPTER_SEQUENCE`, `MIN_LENGTH`, `MAX_LENGTH`, `QUALITY_CUTOFF`, `TARGET_TABLE`, `TARGET_FEATURE_SETS`, `MATCHED_MRNA_RESULTS`, `RUN_MOTIF_ANALYSIS`, `RUN_NOVEL_MIRNA` | 21 |
| [Somatic Cancer VCF Annotation](somatic-cancer-vcf-annotation/) | `SOMATIC_VCF`, `SAMPLE_METADATA`, `GENOME_FASTA`, `GENE_ANNOTATION_GTF`, `GENOME_ASSEMBLY`, `POPULATION_FREQUENCIES`, `CANCER_GENE_TABLE`, `CANCER_VARIANT_ANNOTATIONS`, `TARGET_REGIONS_BED`, `GENE_SETS` | 14 |
| [Structural VCF Annotation](structural-vcf-annotation/) | `STRUCTURAL_VCF`, `SAMPLE_METADATA`, `GENOME_FASTA`, `GENE_ANOTATION_GTF`, `GENOME_ASSEMBLY`, `CYTOBAND_TABLE`, `REPEAT_REGIONS_BED`, `SEGMENTAL_DUPLICATIONS_BED`, `KNOWN_SV_TABLE`, `DISEASE_GENE_TABLE`, `GENE_SETS` | 14 |
| [Target ChEMBL Lookup and Analog Discovery](target-chembl-lookup-and-analog-discovery/) | `TARGET`, `SPECIES`, `MECHANISM`, `MIN_PCHEMBL`, `TOP_N_TABLE`, `TOP_N_SELECTIVITY`, `TOP_N_FULL`, `QUERY_SMILES`, `QUERY_CHEMBL_ID`, `QUERY_PUBCHEM_CID`, `SIMILARITY_THRESHOLD`, `MAX_ANALOGS`, `CHEMBL_LIMIT`, `PUBCHEM_LIMIT`, `FETCH_PUBCHEM_SAFETY` | 7 |
| [Target-to-compound Identification](target-to-compound-identification/) | `TARGET_QUERY_FILE`, `ACTIVITY_FILTERS_FILE`, `MECHANISM_TERMS_FILE`, `SELECTIVITY_SETTINGS_FILE`, `RANKING_RULES_FILE`, `REPORT_SETTINGS_FILE` | 15 |
| [Transcription-factor and Pathway-activity Inference](transcription-factor-and-pathway-activity-inference/) | `SIGNED_GENE_STATISTICS_FILE`, `ACTIVITY_INFERENCE_PARAMETERS_FILE`, `NETWORK_SOURCES_FILE`, `CONTRASTS_FILE`, `EXPRESSION_MATRIX_FILE`, `SAMPLE_METADATA_FILE` | 16 |
| [VCF Annotation](vcf-annotation/) | `VCF_FILE`, `GENOME_ASSEMBLY`, `GENOME_FASTA`, `ANNOTATION_GTF`, `KNOWN_VARIANTS`, `PRIORITY_GENES`, `REGULATORY_REGIONS`, `SAMPLE_METADATA`, `PRIORITY_MAX_AF` | 11 |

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

## Credits

The multi-pocket docking recipe is based on the PocketVina software and on workflow code by Ahmet Sarıgün. If you use it, please cite:

- Sarıgün, A. et al. PocketVina Enables Scalable and Highly Accurate Physically Valid Docking through Multi-Pocket Conditioning. arXiv:2506.20043 (2025).
- the P2Rank and AutoDock Vina family papers, listed at https://bioinformatics.mdc-berlin.de/PocketVina/citing.html

The other recipes use published tools that are named in their `recipe.md` files. Please cite those tools when you use their results.

## Maintainers

Akalin Lab team, BIMSB, Max Delbrück Center for Molecular Medicine, Berlin.
