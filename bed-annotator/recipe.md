---
id: bed-annotator
name: BED Annotator
version: 4
type: user
---

# BED Annotator

## What this recipe does
This recipe's main aim is BED Annotator. Checks each BED file for malformed rows, writes one validation report per file, and produces a cleaned interval table for downstream nodes. Resolves the gene annotation for the chosen genome and builds the reduced exon, intron and TSS ranges used for overlap. It also records which annotation was used. Assigns each validated interval to TSS, exon, intron or other, using the prepared annotation, and writes a per-interval table and a category summary. Plots the percentage of intervals assigned to TSS, exon, intron and other as a bar chart, and writes the percentages as a table.

## Steps
1. Data Input
   Collects one or more BED files of genomic intervals and the genome assembly they were generated on. All other settings use built-in defaults.
2. Data Output
   This will be automatically populated as the workflow runs.
3. Validate BED
   Checks each BED file for malformed rows, writes one validation report per file, and produces a cleaned interval table for downstream nodes.
   Code: `template_code/validate_bed.R`
4. Prepare Annotation
   Resolves the gene annotation for the chosen genome and builds the reduced exon, intron and TSS ranges used for overlap. It also records which annotation was used.
   Code: `template_code/prepare_annotation.R`
5. Transcript Overlap
   Assigns each validated interval to TSS, exon, intron or other, using the prepared annotation, and writes a per-interval table and a category summary.
   Code: `template_code/transcript_overlap.R`
6. Overlap Visualization
   Plots the percentage of intervals assigned to TSS, exon, intron and other as a bar chart, and writes the percentages as a table.
   Code: `template_code/overlap_visualization.R`

## Environment
Dependencies are listed in:
- `env/python-requirements.txt` (Python >=3.14)
- `env/r-packages.txt` (R >=4.4)
- `env/system-tools.txt`

## Notes
Review steps, code, and dependencies as needed.
