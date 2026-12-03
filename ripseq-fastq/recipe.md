---
id: ripseq-fastq
cloud_id: xFCh9I6gRs3YiSGkToWC
name: RIPseq FASTQ
version: 1
type: user
---

# RIPseq FASTQ

## What this recipe does
This recipe's main aim is RIPseq FASTQ. Validates the RIP-seq FASTQ workflow inputs before preprocessing. It checks that the sample sheet, FASTQ files, genome FASTA, annotation GTF, contaminant FASTA, contrast table, gene annotation, and gene sets exist and are readable. It verifies required sample-sheet columns, sample ID uniqueness, supported read layouts, paired-end FASTQ consistency, RIP/input assay labels, condition labels, contrast compatibility, and basic reference-file structure. It writes validation issues, sample summaries, FASTQ file summaries, and an input summary for downstream nodes. Inspects RIP-seq FASTQ files after input validation. It reads the sample sheet, scans each FASTQ mate, estimates read counts, read-length distributions, base composition, GC content, mean quality, low-quality read fraction, ambiguous-base fraction, and adapter evidence. It writes per-file and per-sample QC tables, simple SVG plots, adapter summaries, and an HTML report for read-level QC before trimming and contaminant depletion. Checks that the genome FASTA, annotation GTF, contaminant FASTA, optional gene annotation table, and optional gene sets are readable and mutually consistent. It validates chromosome names, GTF coordinates, exon/gene annotations, gene_id availability for downstream counting, and overlap between annotation genes and optional reporting resources. It writes reference summaries, compatibility checks, issue tables, and a small HTML report for downstream index building and aligned-read counting. Collects the main RIP-seq workflow outputs into one final report folder. It writes an HTML index and JSON/TSV manifests linking validation, metadata, standardized counts, normalized counts, QC plots, RIP enrichment results, enriched RNA summaries, and gene-set enrichment outputs.

## Steps
1. Data Input
   Collects the RIP-seq FASTQ workflow inputs and analysis settings. The workflow starts from a sample sheet describing RIP/input FASTQ files, experimental conditions, assays, and replicates, plus genome annotation resources, contaminant references, contrast definitions, optional gene annotations, and optional gene sets. These inputs are saved as input.json and passed to downstream nodes for FASTQ validation, read preprocessing, alignment, read counting, RIP enrichment analysis, QC, gene-set enrichment, and final reporting.
2. Validate RIP-seq FASTQ Inputs
   Validates the RIP-seq FASTQ workflow inputs before preprocessing. It checks that the sample sheet, FASTQ files, genome FASTA, annotation GTF, contaminant FASTA, contrast table, gene annotation, and gene sets exist and are readable. It verifies required sample-sheet columns, sample ID uniqueness, supported read layouts, paired-end FASTQ consistency, RIP/input assay labels, condition labels, contrast compatibility, and basic reference-file structure. It writes validation issues, sample summaries, FASTQ file summaries, and an input summary for downstream nodes.
   Code: `template_code/validate_rip_seq_fastq_inputs.py`
3. Inspect FASTQ Files
   Inspects RIP-seq FASTQ files after input validation. It reads the sample sheet, scans each FASTQ mate, estimates read counts, read-length distributions, base composition, GC content, mean quality, low-quality read fraction, ambiguous-base fraction, and adapter evidence. It writes per-file and per-sample QC tables, simple SVG plots, adapter summaries, and an HTML report for read-level QC before trimming and contaminant depletion.
   Code: `template_code/inspect_fastq_files.py`
4. Check Genome Annotation
   Checks that the genome FASTA, annotation GTF, contaminant FASTA, optional gene annotation table, and optional gene sets are readable and mutually consistent. It validates chromosome names, GTF coordinates, exon/gene annotations, gene_id availability for downstream counting, and overlap between annotation genes and optional reporting resources. It writes reference summaries, compatibility checks, issue tables, and a small HTML report for downstream index building and aligned-read counting.
   Code: `template_code/check_genome_annotation.py`
5. Prepare Sample Metadata
   Creates analysis-ready RIP-seq sample metadata from the FASTQ sample sheet. It standardizes sample, condition, and assay labels, removes FASTQ path columns from the metadata table, validates the contrast definitions against the available sample groups, and writes coldata.tsv, sample_metadata.tsv, prepared contrasts.tsv, and contrast/sample summaries for downstream count collation and RIP enrichment analysis.
   Code: `template_code/prepare_sample_metadata.py`
6. Trim and QC Reads
   Trims RIP-seq FASTQ reads with Trimmomatic. It reads the validated sample sheet, supports paired-end and single-end samples, writes trimmed FASTQ files into a dedicated output folder, records Trimmomatic logs, counts reads before and after trimming, tracks paired/unpaired outputs, and writes a trimmed-read manifest for contaminant depletion and alignment.
   Code: `template_code/trim_and_qc_reads.py`
7. Build Contaminant Index
   Builds a Bowtie index from the validated contaminant reference FASTA, typically rRNA/tRNA or other abundant non-target sequences. It writes the Bowtie index files, captures the build log, records a manifest of generated index files, and produces metadata used by the contaminant-depletion node.
   Code: `template_code/build_contaminant_index.py`
8. Build Genome Index
   Builds a HISAT2 genome index from the validated genome FASTA for downstream RIP-seq read alignment. It copies the reference FASTA into the node output folder, runs hisat2-build, captures the build log, verifies that index files were produced, and writes a manifest with the index prefix and reference metadata for the alignment node.
   Code: `template_code/build_genome_index.py`
9. Deplete rRNA/tRNA Reads
   Removes reads that align to the contaminant reference index, typically rRNA/tRNA and other abundant non-target sequences. It uses Bowtie to detect contaminant-aligning reads, filters those reads from the trimmed FASTQ files while preserving paired-end synchronization, and writes depleted FASTQ files, alignment logs, contaminant SAM files, read-retention summaries, and a manifest for genome alignment.
   Code: `template_code/deplete_rrna_trna_reads.py`
10. Align RIP-seq Reads
   Aligns contaminant-depleted RIP-seq FASTQ reads to the HISAT2 genome index. It supports paired-end and single-end samples, writes SAM/BAM alignment outputs, sorts and indexes BAM files with samtools, captures per-sample HISAT2 and samtools logs, extracts alignment-rate summaries, and writes a BAM manifest for read counting.
   Code: `template_code/align_rip_seq_reads.py`
11. Count Aligned Reads
   Counts aligned RIP-seq reads overlapping annotated exon features. It reads the BAM manifest from the alignment node and the GTF annotation from the input configuration, collapses exon intervals by gene_id, counts reads per gene with Bioconductor overlap counting, and writes one count table per sample plus a manifest and summary for downstream RIP count-matrix construction.
   Code: `template_code/count_aligned_reads.R`
12. Collate RIP Count Matrix
   Combines per-sample gene count files from the aligned-read counting step into a single gene-by-sample raw count matrix. It preserves the sample order from prepared metadata, carries gene names when available, copies prepared metadata and contrasts into the output folder, and writes path metadata so the downstream count-table RIP-seq analysis nodes can reuse the same structure as the count-based recipe.
   Code: `template_code/collate_rip_count_matrix.py`
13. Validate RIP-seq Count Inputs
   Validates the collated RIP-seq count-table inputs before downstream normalization and enrichment analysis. It checks that the raw gene count matrix, prepared sample metadata, and contrast table exist and are readable; verifies unique feature IDs, numeric non-negative integer counts, sample-name agreement between counts and metadata, RIP/input assay labels, and valid contrast groups; then writes canonical validated copies for downstream RIP-seq count analysis nodes.
   Code: `template_code/validate_rip_seq_count_inputs.py`
14. Standardize RIP Count Matrix
   Creates a DESeq2-ready raw count matrix from the validated RIP-seq count inputs. It reads the validated count matrix and metadata, preserves metadata sample order, removes all-zero genes, verifies numeric non-negative integer counts, carries gene annotations when available, and writes standardized raw counts for normalization, QC, and RIP enrichment analysis.
   Code: `template_code/standardize_rip_count_matrix.py`
15. Normalize RIP Counts
   Reads log2‑CPM matrix, applies quantile normalization, saves normalized matrix and a PCA plot.
   Code: `template_code/normalize_rip_counts.py`
16. RIP Enrichment Analysis
   Tests RIP-seq contrasts defined in the prepared contrast table. For each contrast, it compares normalized RIP/input or condition-specific RIP signal, computes log2 fold change, group means, permutation/Welch-style p-values, Benjamini-Hochberg adjusted p-values, significance calls, and writes one result table and HTML summary per contrast.
   Code: `template_code/rip_enrichment_analysis.R`
17. RIP-seq QC
   Generates quality-control summaries for the RIP-seq count workflow. It reports library sizes, detected genes, size factors, normalized-count distributions, sample correlations, assay/condition-level summaries, and basic RIP-vs-input signal diagnostics. Outputs are written as TSV tables, SVG plots, a JSON summary, and an HTML QC report.
   Code: `template_code/rip_seq_qc.py`
18. Summarize Enriched RNAs
   Collects significant RIP-enriched RNAs across all contrasts, summarizes enrichment direction, ranks recurrent enriched RNAs, adds available gene annotations, optionally checks expected enriched RNAs, and writes compact tables plus an HTML summary report for downstream gene-set enrichment and final reporting.
   Code: `template_code/summarize_enriched_rnas.py`
19. Gene Set Enrichment
   Collects significant RIP-enriched RNAs across all contrasts, summarizes enrichment direction, ranks recurrent enriched RNAs, adds available gene annotations, optionally checks expected enriched RNAs, and writes compact tables plus an HTML summary report for downstream gene-set enrichment and final reporting.
   Code: `template_code/gene_set_enrichment.py`
20. Final RIP-seq Report Index
   Collects the main RIP-seq workflow outputs into one final report folder. It writes an HTML index and JSON/TSV manifests linking validation, metadata, standardized counts, normalized counts, QC plots, RIP enrichment results, enriched RNA summaries, and gene-set enrichment outputs.
   Code: `template_code/final_rip_seq_report_index.py`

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
