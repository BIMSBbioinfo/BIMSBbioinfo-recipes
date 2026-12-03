---
id: smallrnaseq
cloud_id: FdMBRhGnyotTJ88nNx4a
name: SmallRNAseq
version: 1
type: user
---

# SmallRNAseq

## What this recipe does
This recipe's main aim is SmallRNAseq. Validates the small RNA-seq workflow inputs before analysis. It checks that the sample sheet, FASTQ directory, miRNA reference FASTA, contaminant FASTA, genome FASTA, genome annotation GTF, and contrast table exist and are readable. It also validates adapter and length-filter parameters, confirms that sample names are unique, checks that FASTQ paths in the sample sheet exist, and writes a validation report plus a normalized input summary for downstream nodes. Inspects the input small RNA-seq FASTQ files before trimming. It reads the sample sheet or validated FASTQ manifest, checks FASTQ structure, counts reads, summarizes read-length distributions, base composition, quality-score ranges, and adapter presence. It writes per-sample QC tables that help confirm the files look like small RNA libraries before adapter trimming. Provides details about the execution environment, including available tools and why bowtie-build was not found. Collects the main outputs from the small RNA-seq workflow and writes a final HTML index plus a JSON manifest. The index links to input validation, FASTQ QC, trimming QC, contaminant depletion, miRNA reference preparation, miRNA alignment, isomiR QC, known-miRNA quantification, count matrices, normalized counts, differential miRNA expression reports, motif/seed analysis, and target enrichment outputs.

## Steps
1. Data Input
   Defines the input files and analysis parameters for a small RNA-seq workflow. The node provides the sample sheet, FASTQ directory, miRNA reference, contaminant reference, genome/annotation files, contrast table, adapter sequence, length filters, and optional target/motif-analysis inputs. These values are saved to input.json and used by downstream workflow nodes.
2. Validate SmallRNA Inputs
   Validates the small RNA-seq workflow inputs before analysis. It checks that the sample sheet, FASTQ directory, miRNA reference FASTA, contaminant FASTA, genome FASTA, genome annotation GTF, and contrast table exist and are readable. It also validates adapter and length-filter parameters, confirms that sample names are unique, checks that FASTQ paths in the sample sheet exist, and writes a validation report plus a normalized input summary for downstream nodes.
   Code: `template_code/validate_smallrna_inputs.py`
3. Inspect FASTQ Files
   Inspects the input small RNA-seq FASTQ files before trimming. It reads the sample sheet or validated FASTQ manifest, checks FASTQ structure, counts reads, summarizes read-length distributions, base composition, quality-score ranges, and adapter presence. It writes per-sample QC tables that help confirm the files look like small RNA libraries before adapter trimming.
   Code: `template_code/inspect_fastq_files.py`
4. Build Contaminant Index
   Provides details about the execution environment, including available tools and why bowtie-build was not found.
   Code: `template_code/build_contaminant_index.py`
5. Prepare miRNA Reference
   Prepares the mature miRNA reference for known-miRNA quantification. It reads the miRBase-like mature FASTA file, filters records by species prefix such as hsa, converts RNA bases from U to T for Bowtie compatibility, validates sequence names and bases, writes a filtered mature-miRNA FASTA, and creates a SAF annotation file for featureCounts-based quantification.
   Code: `template_code/prepare_mirna_reference.py`
6. Prepare Sample Metadata And Design
   Prepares the sample metadata and contrast design for small RNA-seq analysis. It reads the sample sheet, standardizes sample identifiers, conditions, batches, FASTQ paths, and paired-end flags, validates that sample names are unique, writes a DESeq2-ready colData table, copies and validates the contrast table, and records a clean design summary for downstream quantification and differential miRNA expression nodes.
   Code: `template_code/prepare_sample_metadata_and_design.py`
7. Trim SmallRNA
   Runs cutadapt to trim adapters and length‑filter small RNA FASTQ files, writes trimmed FASTQ files and a summary TSV of read counts.
   Code: `template_code/trim_smallrna.py`
8. Build miRNA Bowtie Index
   Builds a Bowtie1 index from the prepared mature miRNA FASTA. It uses the filtered species-specific miRNA reference produced by the previous node, validates that the FASTA contains usable short RNA sequences, runs bowtie-build, writes build logs, and records the index prefix and generated index files for downstream miRNA alignment.
   Code: `template_code/build_mirna_bowtie_index.py`
9. Deplete Contaminant Reads
   Removes contaminant reads from trimmed small RNA-seq FASTQ files. It aligns trimmed reads against the Bowtie contaminant index built from rRNA, tRNA, snRNA, snoRNA, adapter-dimer, or other unwanted sequences, keeps the reads that do not align to contaminants, writes per-sample Bowtie logs, and creates a contaminant-depleted FASTQ manifest for downstream miRNA alignment.
   Code: `template_code/deplete_contaminant_reads.py`
10. QC Trimmed Reads
   Assesses adapter-trimmed small RNA FASTQ files before contaminant depletion and miRNA alignment. The node reads the trimmed FASTQ manifest, checks FASTQ integrity, summarizes retained read counts, read-length distributions, residual adapter sequence, N content, mean quality, base composition, and per-position quality, then writes QC tables plus an HTML report in qc_trimmed_reads.
   Code: `template_code/qc_trimmed_reads.py`
11. Align Reads To miRNA Reference
   Aligns contaminant-depleted small RNA reads to the prepared mature miRNA Bowtie index. It uses Bowtie1 with short-read settings suitable for miRNA-length reads, writes one SAM alignment file per sample, saves unmapped reads for optional residual-genome analysis, records alignment logs, and creates an alignment manifest for known-miRNA quantification.
   Code: `template_code/align_reads_to_mirna_reference.py`
12. Quantify Known miRNAs
   Quantifies known mature miRNAs from the miRNA-reference alignment files. It reads the SAM alignment manifest, uses the prepared mature-miRNA SAF/reference list to define the expected miRNA features, counts mapped reads per mature miRNA sequence, writes one per-sample count table, and records a count-file manifest for downstream count-matrix collation and differential expression analysis.
   Code: `template_code/quantify_known_mirnas.py`
13. SmallRNA Length And IsomiR QC
   Summarizes small RNA read lengths and simple isomiR patterns from the mature-miRNA alignment files. The node reads the miRNA SAM alignment manifest and prepared mature miRNA reference, computes aligned read-length distributions, classifies reads as canonical, 5-prime shifted, 3-prime truncated/extended, mismatch, or indel/clipped isomiRs, and writes per-sample QC tables plus an HTML report.
   Code: `template_code/smallrna_length_and_isomir_qc.py`
14. Collate miRNA Count Matrix
   Combines per-sample known-miRNA count files into a single miRNA-by-sample raw count matrix. It preserves the sample order from the prepared metadata, validates that every metadata sample has a count file, checks that count values are non-negative integers, copies the prepared sample metadata and contrast table, and writes downstream-compatible count-table inputs.
   Code: `template_code/collate_mirna_count_matrix.py`
15. Validate miRNA Count Data
   Validates the collated miRNA count-table inputs before downstream analysis. It checks that the raw miRNA count matrix, sample metadata, and contrast table exist and are readable; verifies that counts are numeric non-negative integers; confirms that sample names match between the count matrix and metadata; checks that contrast variables and group labels are present; and writes validation reports for downstream standardization and differential expression.
   Code: `template_code/validate_mirna_count_data.py`
16. Standardize miRNA Count Matrix
   Creates a DESeq2-ready raw miRNA count matrix from the validated collated count table. It preserves the sample order from the prepared metadata, checks that miRNA feature IDs are unique, verifies that counts are numeric non-negative integers, removes all-zero miRNA rows, writes standardized count-matrix outputs, and copies the metadata and contrast files for downstream normalization and differential expression.
   Code: `template_code/standardize_mirna_count_matrix.py`
17. Normalize miRNA
   Normalizes the standardized raw miRNA count matrix using DESeq2 size-factor normalization. The node reads the standardized miRNA count matrix and sample metadata, estimates size factors with the poscounts method, which is better suited to sparse small RNA count data, and writes normalized miRNA counts, per-sample size factors, and a normalization summary for downstream QC and differential expression analysis.
   Code: `template_code/normalize_mirna.R`
18. Differential miRNA Expression Report
   Runs DESeq2 on raw miRNA counts, outputs a results table, MA and volcano plots, and a summary of significant miRNAs.
   Code: `template_code/differential_mirna_expression_report.R`
19. Target Enrichment
   Performs target-level interpretation of differentially expressed miRNAs. The node reads DESeq2 miRNA result tables, a miRNA-to-target table, and optionally GMT target gene sets plus matched mRNA differential-expression results. It identifies targets of upregulated and downregulated miRNAs, tests target gene-set enrichment, summarizes recurrent target genes, optionally reports inverse miRNA-mRNA pairs, and writes tables plus an HTML report.
   Code: `template_code/target_enrichment.py`
20. Motif Seed Analysis
   Analyzes mature miRNA seed motifs among differentially expressed miRNAs. The node reads the prepared mature miRNA reference and DESeq2 result tables, extracts canonical seed sequences from positions 2-7 and 2-8, classifies miRNAs as upregulated, downregulated, or not significant, tests seed enrichment in regulated groups, summarizes first-base and positional nucleotide composition, and writes tables plus an HTML report
   Code: `template_code/motif_seed_analysis.py`
21. Final SmallRNA Report Index
   Collects the main outputs from the small RNA-seq workflow and writes a final HTML index plus a JSON manifest. The index links to input validation, FASTQ QC, trimming QC, contaminant depletion, miRNA reference preparation, miRNA alignment, isomiR QC, known-miRNA quantification, count matrices, normalized counts, differential miRNA expression reports, motif/seed analysis, and target enrichment outputs.
   Code: `template_code/final_smallrna_report_index.py`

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
