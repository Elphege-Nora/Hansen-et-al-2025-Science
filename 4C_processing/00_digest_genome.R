source("scripts/digestGenome.R")

RE1 <- "GATC"
RE2 <- "GTAC"
genome <- BSgenome.Mmusculus.UCSC.mm10::BSgenome.Mmusculus.UCSC.mm10

digestGenome(
  RE1, RE2, genome,
  out = "fragments/DpnII_Csp6I/mm10.bed"
)