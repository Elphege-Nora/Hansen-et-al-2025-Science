library(glue)

outdir <- "bam"
if (!dir.exists(outdir)) dir.create(outdir)

for (fq in list.files("fastq_split", full.names = TRUE)) {
  
  out <- gsub(".fastq.gz", ".bam", basename(fq), fixed = TRUE)
  out <- glue("{outdir}/{out}")
  
  map <- paste(
    glue("bwa aln -t 40 /DATA/users/moreno/references/mm10/GRCm38.primary_assembly.genome.fa.gz {fq} |"),
    glue("bwa samse /DATA/users/moreno/references/mm10/GRCm38.primary_assembly.genome.fa.gz - {fq} |"),
    glue("samtools view -h -F 4 -q 3 - | samtools sort -o {out}"),
    sep = " "
  )
  message(map)
  system(map)
  
  system(glue("samtools index {out}"))
  
}


