# Load packages
library(Biostrings)
library(data.table)

filterByPrimerSingleEnd <- function(fq1, primer, max.mismatch, RE = NULL) {
  
  # Find primer hits in first set of reads, allowing for max.mismatch mismatches
  # and keep only VP primers with > 1000 reads
  hits <- vcountPattern(primer, fq1, max.mismatch = max.mismatch) > 0
  if (sum(hits) < 1000) return(NULL)
  
  # Keep reads with primer hits
  fq1_filtered <- fq1[hits]
  
  if (!is.null(RE)) {
    # Find RE cut site positions
    RE_pos <- vmatchPattern(RE, fq1_filtered)
    # Keep reads with a cut site
    hits <- lengths(RE_pos) == 1
    fq1_filtered <- fq1_filtered[hits]
    # Get ranges from start of RE sites to ends of reads
    trim_ranges <- IRanges(start(unlist(RE_pos[hits])), width(fq1_filtered))
    # Extract reads at specified ranges
    fq1_filtered <- subseq(fq1_filtered, trim_ranges)
    # Trim the base qualities as well
    quals <- subseq(mcols(fq1_filtered)$qualities, trim_ranges)
    mcols(fq1_filtered)$qualities <- quals
  }
  
  return(fq1_filtered)
}


splitSingleEndReads <- function(r1, primers, max.mismatch, prefix) {
  
  # Read fastq files
  message("------ Reading R1 reads ------")
  fq1 <- readDNAStringSet(r1, format = "fastq", with.qualities = TRUE)
  
  # Read primer table
  if (is.character(primers)) primers <- fread(primers)
  
  #### Find reads which contain VP primers and trim the reads up to RE1 site
  message("------ Splitting viewpoints and trimming primers ------")
  
  # Subset forward primers from primer table
  r1_primers <- DNAStringSet(primers[direction == "fwd", primer_seq])
  names(r1_primers) <- primers[direction == "fwd", vp_name]
  
  # For each forward primer, subset reads which contain the primer sequence
  # (allowing up to max.mismatch mismatches) and the RE1 cut site. Trim reads
  # up to RE1 sites.
  split_reads <- lapply(r1_primers, function(primer) {
    RE1 <- primers[primer_seq == as.character(primer), re1]
    filterByPrimerSingleEnd(fq1, primer, max.mismatch, RE = RE1)
  })
  split_reads <- split_reads[!sapply(split_reads, is.null)]
  
  # Write split files
  message("------ Writing fastq files ------")
  lapply(setNames(nm = names(split_reads)), function(x) {
    writeXStringSet(split_reads[[x]],
                    paste0(prefix, ".", x, ".fastq.gz"),
                    append = FALSE, compress = "gzip",
                    format = "fastq")
  })
  
}
