---
id: bsseq-fastq
cloud_id: 8DPK66T6VJFPJc7pz6QW
name: BSseq FASTQ
version: 1
type: user
---

# BSseq FASTQ

## What this recipe does
This recipe's main aim is BSseq FASTQ. Validates the required inputs for a BS-seq workflow starting from paired-end FASTQ files. It checks the sample sheet, paired FASTQ paths, reference genome FASTA, gene annotation GTF, contrast definitions, and gene-set file. It also inspects FASTQ structure, read lengths, sample-group consistency, contrast labels, and basic reference/annotation compatibility, then writes validation reports and standardized path summaries for downstream nodes. Inspects the validated BS-seq FASTQ files without modifying them. It checks FASTQ structure, read length distributions, per-position base composition, per-position quality, adapter signal, N content, and paired-end read-count consistency, then writes QC tables, SVG plots, an HTML report, and a machine-readable summary for downstream review. Creates a standardized BS-seq sample design table from the validated input sample sheet. It normalizes sample IDs, preserves condition, replicate, FASTQ paths, library layout, library type, and assay fields, validates contrast definitions against the metadata, and writes clean coldata.tsv, sample_metadata.tsv, contrasts.tsv, summary tables, and an HTML report for downstream trimming, alignment, methylation extraction, and differential methylation analysis. Collects the main outputs from the BS-seq FASTQ workflow and writes a final HTML report index plus a JSON manifest. The report links to input validation, FASTQ QC, trimming, genome indexing, bisulfite alignment, deduplication, methylation extraction, methylation count and percentage matrices, coverage QC, exploratory methylation analysis, differential methylation results, genomic annotation, and functional enrichment outputs.

## Steps
1. Data Input
   Collects paired-end bisulfite sequencing FASTQ files, sample metadata, reference genome, gene annotation, contrast definitions, and gene sets for a complete BS-seq analysis from raw reads. These inputs support downstream FASTQ QC, trimming, bisulfite genome indexing, alignment, methylation extraction, methylation count/percentage table construction, differential methylation analysis, genomic annotation, enrichment, and final reporting.
2. Validate BS-seq FASTQ Inputs
   Validates the required inputs for a BS-seq workflow starting from paired-end FASTQ files. It checks the sample sheet, paired FASTQ paths, reference genome FASTA, gene annotation GTF, contrast definitions, and gene-set file. It also inspects FASTQ structure, read lengths, sample-group consistency, contrast labels, and basic reference/annotation compatibility, then writes validation reports and standardized path summaries for downstream nodes.
   Code: `template_code/validate_bs_seq_fastq_inputs.py`
3. Inspect FASTQ Files
   Inspects the validated BS-seq FASTQ files without modifying them. It checks FASTQ structure, read length distributions, per-position base composition, per-position quality, adapter signal, N content, and paired-end read-count consistency, then writes QC tables, SVG plots, an HTML report, and a machine-readable summary for downstream review.
   Code: `template_code/inspect_fastq_files.py`
4. Prepare Sample Metadata
   Creates a standardized BS-seq sample design table from the validated input sample sheet. It normalizes sample IDs, preserves condition, replicate, FASTQ paths, library layout, library type, and assay fields, validates contrast definitions against the metadata, and writes clean coldata.tsv, sample_metadata.tsv, contrasts.tsv, summary tables, and an HTML report for downstream trimming, alignment, methylation extraction, and differential methylation analysis.
   Code: `template_code/prepare_sample_metadata.py`
5. Check Reference Genome
   Checks the reference files required for BS-seq analysis. It validates the genome FASTA, gene annotation GTF, and gene-set file; summarizes contigs, GC content, cytosine methylation contexts, annotation feature counts, gene coordinates, and gene-set overlap with the annotation; then writes reference QC tables, a manifest, and an HTML report for downstream bisulfite indexing, methylation extraction, region annotation, enrichment, and final reporting.
   Code: `template_code/check_reference_genome.py`
6. Trim and QC BS-seq Reads
   Trims paired-end BS-seq FASTQ files using fastp. It reads the prepared sample metadata, applies adapter detection, base-quality filtering, minimum-length filtering, and paired-end consistency checks, then writes trimmed FASTQ files, per-sample fastp HTML/JSON reports, logs, read-retention summaries, and post-trimming FASTQ QC metrics for downstream bisulfite alignment.
   Code: `template_code/trim_and_qc_bs_seq_reads.py`
7. Build Bisulfite Genome Index
   Builds a Bismark-compatible bisulfite genome index from the validated reference FASTA. It prepares a dedicated reference folder, copies or decompresses the genome FASTA into it, runs bismark_genome_preparation with Bowtie2 indexing, captures logs, checks that the converted bisulfite genome index files were created, and writes a manifest for downstream BS-seq alignment.
   Code: `template_code/build_bisulfite_genome_index.py`
8. Align Bisulfite Reads
   Aligns trimmed paired-end BS-seq reads to the prepared bisulfite genome using Bismark with Bowtie2. It reads the trimmed FASTQ manifest and bisulfite genome index manifest, runs one Bismark alignment per sample, captures alignment reports and logs, creates standardized BAM paths, produces sorted/indexed BAMs for QC, and writes an alignment manifest for deduplication and downstream methylation extraction.
   Code: `template_code/align_bisulfite_reads.py`
9. Deduplicate Alignments
   Removes PCR/optical duplicate alignments from Bismark BAM files using deduplicate_bismark. It reads the Bismark BAM manifest from the alignment node, runs paired-end deduplication per sample, captures deduplication reports and logs, creates standardized deduplicated BAM paths, produces sorted/indexed deduplicated BAMs for QC, and writes a manifest for methylation extraction.
   Code: `template_code/deduplicate_alignments.py`
10. Alignment QC
   Summarizes BS-seq alignment quality before and after deduplication. It combines Bismark mapping metrics, deduplication metrics, samtools flagstat, and samtools idxstats; checks mapping efficiency, duplicate fraction, paired-read consistency, and contig-level alignment distribution; then writes QC tables, SVG plots, logs, and an HTML report for review before methylation extraction.
   Code: `template_code/alignment_qc.py`
11. Extract Methylation Calls
   Extracts cytosine methylation calls from deduplicated Bismark BAM files. It runs bismark_methylation_extractor for each sample, generates CpG/CHG/CHH methylation outputs, bedGraph and coverage files, cytosine reports, M-bias reports, and per-sample logs, then writes a manifest for building methylation count and percentage tables.
   Code: `template_code/extract_methylation_calls.py`
12. Build Methylation Count and Percentage Tables
   Converts Bismark methylation extraction outputs into analysis-ready methylation count and percentage tables. It reads per-sample Bismark coverage files, builds cytosine-level methylated-count, total-coverage, and percent-methylation matrices, preserves sample order from prepared metadata, summarizes CpG/CHG/CHH methylation context counts when cytosine reports are available, and writes standardized files for validation, coverage QC, exploratory analysis, and differential methylation testing.
   Code: `template_code/build_methylation_count_and_percentage_tables.py`
13. Validate Methylation  Count Data
   Validates analysis-ready BS-seq methylation count and percentage tables. It checks that methylated counts, unmethylated counts, total coverage, and percent methylation matrices are present, numeric, non-negative, internally consistent, and aligned to the same cytosines and samples. It also verifies sample metadata and contrast definitions, summarizes coverage completeness, and writes validated copies for downstream coverage QC, exploratory analysis, and differential methylation testing.
   Code: `template_code/validate_methylation__count_data.py`
14. Methylation Coverage QC
   Assesses BS-seq methylation coverage and sample-level methylation quality from validated count tables. It summarizes per-sample coverage depth, covered cytosine counts, 5x/10x coverage, missingness, global methylation percentage, context-level methylation, and per-cytosine coverage distribution, then writes QC tables, SVG plots, issue flags, and an HTML report for review before exploratory and differential methylation analysis.
   Code: `template_code/methylation_coverage_qc.py`
15. Exploratory Methylation Analysis
   Performs exploratory analysis of validated BS-seq methylation percentages. It selects informative cytosines, imputes remaining missing values with cytosine-level means, computes sample correlations and distances, runs a dependency-free PCA-style ordination, performs simple hierarchical clustering, and writes exploratory tables, SVG plots, and an HTML report for assessing sample structure before differential methylation analysis.
   Code: `template_code/exploratory_methylation_analysis.py`
16. Differential Methylation Analysis
   Compares methylation levels between sample groups defined in the contrast table. The node reads validated methylated and unmethylated count matrices, sample metadata, cytosine annotation, and contrasts; performs per-cytosine differential methylation tests using aggregated methylated/unmethylated counts; adjusts p-values with Benjamini-Hochberg FDR; reports significant differentially methylated cytosines and candidate differentially methylated regions; and writes summary plots and HTML reports.
   Code: `template_code/differential_methylation_analysis.py`
17. Annotate Differentially Methylated Regions
   Annotates significant differentially methylated cytosines and candidate methylated regions with overlapping or nearest genes from the checked genome annotation. The node classifies each site or region as promoter, gene body, upstream, downstream, or intergenic, summarizes differential methylation at gene level, and writes annotated tables plus an HTML report for downstream enrichment and final reporting.
   Code: `template_code/annotate_differentially_methylated_regions.py`
18. Functional Enrichment
   Tests whether genes affected by differential methylation are enriched in curated gene sets. The node uses the gene-level methylation summaries from the annotation step, separates all significant, hypermethylated, and hypomethylated gene sets, performs Fisher exact over-representation tests against the annotated gene universe, adjusts p-values with Benjamini-Hochberg FDR, and writes enrichment tables, SVG plots, and HTML reports.
   Code: `template_code/functional_enrichment.py`
19. Final BS-seq FASTQ Report Index
   Collects the main outputs from the BS-seq FASTQ workflow and writes a final HTML report index plus a JSON manifest. The report links to input validation, FASTQ QC, trimming, genome indexing, bisulfite alignment, deduplication, methylation extraction, methylation count and percentage matrices, coverage QC, exploratory methylation analysis, differential methylation results, genomic annotation, and functional enrichment outputs.
   Code: `template_code/final_bs_seq_fastq_report_index.py`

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
