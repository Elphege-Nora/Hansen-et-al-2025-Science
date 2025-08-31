source("scripts/splitSingleEndReads.R")

primers <- "primers.txt"
fq <- list.files("fastq_raw", "fastq", full.names = TRUE)
names(fq) <- stringr::str_extract(basename(fq), "^.+(?=_R1)")

outdir <- "fastq_split"
if (!dir.exists(outdir)) dir.create(outdir)

for (k in seq_along(fq)) {
  
  prefix <- paste0(outdir, "/", names(fq)[k])
  
  message(paste("Splitting input files:", fq[k]))
  message(paste("Output:", paste0(prefix, ".fastq.gz")))
  
  splitSingleEndReads(r1 = fq[k],
                      primers = primers,
                      max.mismatch = 2,
                      prefix = prefix)
}
