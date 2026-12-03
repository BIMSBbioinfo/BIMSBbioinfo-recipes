# Mock BED file (tab-delimited) with columns: chrom, start, end (0‑based start)
# Replace or edit the placeholder lines below as needed
bed_content <- "chr1\t1000\t2000\nchr2\t1500\t2500\nchrX\t5000\t6000\n"
writeLines(bed_content, "mock_intervals.bed")

# Parameter: genome assembly (e.g., hg38, hg19, mm10)
genome_assembly <- "hg38"

# Assemble the test input list matching the expected slots
test_input <- list(
  GENOME_ASSEMBLY = genome_assembly,
  BED_FILE = "mock_intervals.bed"
)

# Write test_input.json (pretty‑printed)
jsonlite::write_json(test_input, "test_input.json", pretty = TRUE, auto_unbox = TRUE)