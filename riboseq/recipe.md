---
id: riboseq
cloud_id: Ja8LnSnkk75eOiuaa2sF
name: Riboseq
version: 2
type: user
---

# Riboseq

## What this recipe does
This recipe's main aim is Riboseq. Validates the input bundle for a Ribo-seq workflow with an optional matched RNA-seq branch. It checks Ribo-seq FASTQ manifests, optional RNA-seq manifests, sample metadata, contrasts, genome/reference files, contaminant references, and analysis parameters. If matched RNA-seq inputs are unavailable, it records that translation-efficiency analysis should be skipped while allowing the Ribo-seq-only workflow to continue. Performs assay-aware FASTQ QC for validated Ribo-seq and optional matched RNA-seq libraries. It summarizes inspected reads, read-length distributions, mean Phred quality, adapter signal, base composition, and whether Ribo-seq reads fall in the expected footprint-size range for downstream trimming, depletion, alignment, and P-site analysis. Prepares contaminant reference sequences for Ribo-seq read depletion. It reads one or more rRNA/tRNA/other contaminant FASTA files from the input configuration, validates FASTA structure, normalizes sequence identifiers, writes a combined contaminant FASTA, and records source/sequence metadata for the downstream contaminant index-building node. Collects the full Ribo-seq workflow output into one final report folder. It writes a complete output manifest, checks which expected files were produced, links preprocessing/QC/alignment/counting/normalization/differential/translation-efficiency/pathway outputs, and creates a final HTML index for reviewing or sharing the workflow results.

## Steps
1. Data Input
   Collects the input files and parameters for a Ribo-seq workflow with an optional matched RNA-seq branch. The required Ribo-seq inputs are used to analyze ribosome-protected fragments, ribosome occupancy, read periodicity, P-site profiles, and differential ribosome footprint abundance. If matched RNA-seq inputs are available, downstream nodes also estimate translation-efficiency changes by comparing Ribo-seq signal against RNA abundance.
2. Validate Ribo-seq Inputs
   Validates the input bundle for a Ribo-seq workflow with an optional matched RNA-seq branch. It checks Ribo-seq FASTQ manifests, optional RNA-seq manifests, sample metadata, contrasts, genome/reference files, contaminant references, and analysis parameters. If matched RNA-seq inputs are unavailable, it records that translation-efficiency analysis should be skipped while allowing the Ribo-seq-only workflow to continue.
   Code: `template_code/validate_ribo_seq_inputs.py`
3. Inspect FASTQ Files
   Performs assay-aware FASTQ QC for validated Ribo-seq and optional matched RNA-seq libraries. It summarizes inspected reads, read-length distributions, mean Phred quality, adapter signal, base composition, and whether Ribo-seq reads fall in the expected footprint-size range for downstream trimming, depletion, alignment, and P-site analysis.
   Code: `template_code/inspect_fastq_files.py`
4. Prepare Contaminant References
   Prepares contaminant reference sequences for Ribo-seq read depletion. It reads one or more rRNA/tRNA/other contaminant FASTA files from the input configuration, validates FASTA structure, normalizes sequence identifiers, writes a combined contaminant FASTA, and records source/sequence metadata for the downstream contaminant index-building node.
   Code: `template_code/prepare_contaminant_references.py`
5. Check Genome Annotation
   Checks the genome FASTA, annotation GTF, and optional transcript FASTA used by the Ribo-seq workflow. It verifies that annotation chromosomes exist in the genome, summarizes genes/transcripts/exons/CDS/UTR features, checks for required gene_id and transcript_id attributes, reports coding-annotation completeness, and writes reference manifests for downstream genome indexing and feature-assignment nodes.
   Code: `template_code/check_genome_annotation.py`
6. Prepare Sample Metadata
   Creates a clean experimental design table for the Ribo-seq workflow. It merges the validated Ribo-seq FASTQ manifest, optional RNA-seq FASTQ manifest, sample metadata, and contrasts into consistent downstream files. It records assay type, condition, replicate, batch, biological sample matching, contrast definitions, and whether the optional matched RNA-seq branch is available for translation-efficiency analysis
   Code: `template_code/prepare_sample_metadata.py`
7. Trim Adapter and Size-Select Reads
   Trims sequencing adapters from validated Ribo-seq FASTQ files, then keeps only reads in the expected ribosome-protected-fragment size range. If matched RNA-seq FASTQs are present, it trims adapters for those reads too but does not apply the Ribo-seq footprint size filter. It writes cleaned FASTQ files, updated manifests, per-sample trimming summaries, and post-trimming read-length distributions.
   Code: `template_code/trim_adapter_and_size_select_reads.py`
8. Build Contaminant Index
   Builds a Bowtie contaminant index from the prepared rRNA/tRNA contaminant FASTA. If no contaminant reference was provided, it records that contaminant depletion should be skipped and lets the workflow continue. Otherwise, it runs bowtie-build, writes index files and logs, and records a manifest for the downstream contaminant-depletion node.
   Code: `template_code/build_contaminant_index.py`
9. Build Genome Index
   Builds the genome alignment index from the checked genome FASTA and annotation GTF. By default it builds a HISAT2 genome index for Ribo-seq and optional matched RNA-seq alignment; if ALIGNER is set to star, it builds a STAR genome index instead. It also records index paths, logs, reference files, and optional HISAT2 splice-site annotations for downstream alignment nodes.
   Code: `template_code/build_genome_index.py`
10. Check Matched RNA-seq Branch
   Checks whether the optional matched RNA-seq branch is available and usable for translation-efficiency analysis. It verifies the RNA-seq FASTQ manifest, RNA-seq sample metadata, Ribo/RNA matched sample table, and sample-condition consistency. If RNA-seq is absent, the node writes a skipped status instead of failing the workflow.
   Code: `template_code/check_matched_rna_seq_branch.py`
11. Deplete rRNA/tRNA Reads
   Removes rRNA/tRNA and other contaminant reads from the trimmed Ribo-seq libraries using the Bowtie contaminant index. If matched RNA-seq reads are present, it applies the same contaminant-depletion step to that branch. If no contaminant reference/index was provided, it copies the trimmed reads forward unchanged and records that depletion was skipped.
   Code: `template_code/deplete_rrna_trna_reads.py`
12. Align Ribo-seq Reads
   Aligns contaminant-depleted Ribo-seq reads to the indexed genome and writes sorted/indexed BAM files for downstream filtering, P-site inference, periodicity QC, and read counting. If optional matched RNA-seq depleted reads are present, it aligns those too using the same genome index so the later translation-efficiency branch can reuse the outputs.
   Code: `template_code/align_ribo_seq_reads.py`
13. Filter Aligned Reads
   Filters aligned BAM files to keep primary mapped alignments suitable for Ribo-seq downstream analysis. It removes unmapped, secondary, and supplementary alignments, optionally applies a minimum MAPQ threshold, indexes the filtered BAMs, summarizes retained reads, and records read-length distributions needed for later P-site and periodicity QC. Optional matched RNA-seq BAMs are filtered in parallel if present.
   Code: `template_code/filter_aligned_reads.py`
14. Inter P-site Offsets
   Infers P-site offsets for Ribo-seq reads by comparing filtered alignments against annotated start codons. It estimates an offset per read length when enough start-codon signal is available, falls back to the configured P_SITE_OFFSET when evidence is weak, and writes offset tables plus metagene-style start-codon profiles for downstream periodicity QC and feature assignment.
   Code: `template_code/inter_p_site_offsets.py`
15. Assign Reads to Genomic Features
   Assigns filtered Ribo-seq alignments to genomic annotation features using inferred P-site positions. It classifies each usable read as CDS, UTR, exon, gene-body, or intergenic; records gene-level assignment counts by sample, read length, and reading frame; and optionally assigns matched RNA-seq alignments to exon/gene features for later translation-efficiency analysis.
   Code: `template_code/assign_reads_to_genomic_features.py`
16. Ribo-seq QC and Periodicity
   Summarizes Ribo-seq quality metrics after alignment, filtering, P-site inference, and feature assignment. It reports footprint read-length enrichment, CDS/UTR/intergenic assignment fractions, approximate 3-nt periodicity from CDS frame counts, start-codon metagene signal, P-site offset status, and per-sample QC warnings for downstream reporting.
   Code: `template_code/ribo_seq_qc_and_periodicity.py`
17. Build RPF Count Matrix
   Builds analysis-ready gene-by-sample count matrices from feature-assigned alignments. For Ribo-seq, it creates the RPF count matrix, using CDS-assigned reads by default. If matched RNA-seq assignments are available, it also builds an RNA-seq gene count matrix for downstream translation-efficiency analysis. It preserves sample order from the prepared metadata and writes count summaries plus output path metadata.
   Code: `template_code/build_rpf_count_matrix.py`
18. Validate RPF Count Data
   Validates the Ribo-seq RPF count matrix and optional matched RNA-seq count matrix before downstream normalization, differential ribosome occupancy, and translation-efficiency analysis. It checks that count values are non-negative integers, gene IDs are unique, sample columns match prepared metadata, contrasts are valid, and matched Ribo-seq/RNA-seq pairs are available when translation-efficiency analysis is possible.
   Code: `template_code/validate_rpf_count_data.py`
19. Normalize RPF Counts
   Uses DESeq2 size-factor normalization on the validated Ribo-seq RPF count matrix. It writes normalized RPF counts, Ribo-seq size factors, and normalization summaries. If matched RNA-seq counts are available, it normalizes those in parallel so the later translation-efficiency branch can compare Ribo-seq signal with RNA abundance.
   Code: `template_code/normalize_rpf_counts.R`
20. Differential Ribosome Occupancy
   Runs DESeq2 differential analysis on Ribo-seq RPF counts for each contrast. It tests changes in ribosome footprint abundance between conditions, writes per-contrast result tables, significant hit tables, MA plots, volcano plots, p-value histograms, and an HTML report index.
   Code: `template_code/differential_ribosome_occupancy.R`
21. Summarize Matched RNA‑seq
   Summarizes the optional matched RNA-seq branch used for translation-efficiency analysis. It checks whether matched RNA-seq data are available, reports matched Ribo/RNA sample pairs, summarizes RNA-seq raw and normalized count matrices, compares RNA-seq and Ribo-seq gene coverage, writes simple QC plots, and produces a compact HTML report. If RNA-seq is absent, it writes a skipped status instead of failing the workflow.
   Code: `template_code/summarize_matched_rna_seq.py`
22. Summarize Translated Genes
   Summarizes gene-level translation evidence from the Ribo-seq workflow. It identifies genes with reproducible RPF signal, ranks translated genes by normalized ribosome-footprint abundance, annotates them with differential ribosome occupancy and optional translation-efficiency results, writes gene lists for downstream pathway enrichment, and creates a compact HTML summary report.
   Code: `template_code/summarize_translated_genes.py`
23. Translation Efficiency Analysis
   Compares matched Ribo-seq and RNA-seq abundance to estimate translation efficiency. The node uses normalized RPF and RNA-seq counts to compute per-gene log2 translation efficiency, summarizes condition-specific TE changes for each contrast, and runs a DESeq2 interaction model when matched RNA-seq data are available. If the optional RNA-seq branch is absent, it writes a skipped report instead of failing the workflow.
   Code: `template_code/translation_efficiency_analysis.R`
24. Pathway Enrichment
   Tests translated, high-confidence translated, differential ribosome-occupancy, and optional differential translation-efficiency gene lists for pathway enrichment. It reads gene lists from summarize_translated_genes, reads a GMT gene-set file from the input configuration, performs hypergeometric enrichment tests, adjusts p-values with Benjamini-Hochberg FDR correction, and writes per-list enrichment tables, summary plots, and an HTML report.
   Code: `template_code/pathway_enrichment.py`
25. Ribosome Profiling Plots
   Collects the main Ribo-seq analysis outputs and creates an integrated plotting report. It visualizes read-length distributions, frame periodicity, feature assignment, P-site offset summaries, normalized RPF count structure, differential ribosome occupancy results, and optional translation-efficiency results when matched RNA-seq data are available. Outputs are written to a dedicated ribosome_profiling_plots folder as SVG plots, summary tables, an HTML index, and a JSON manifest.
   Code: `template_code/ribosome_profiling_plots.py`
26. Final Ribo-seq Report Index
   Collects the full Ribo-seq workflow output into one final report folder. It writes a complete output manifest, checks which expected files were produced, links preprocessing/QC/alignment/counting/normalization/differential/translation-efficiency/pathway outputs, and creates a final HTML index for reviewing or sharing the workflow results.
   Code: `template_code/final_ribo_seq_report_index.py`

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

