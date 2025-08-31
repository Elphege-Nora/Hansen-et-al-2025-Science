library(data.table)
library(stringr)
library(GenomicAlignments)
library(SummarizedExperiment)
library(BiocParallel)

frags <- fread("fragments/DpnII_Csp6I/mm10.bed")
frags <- makeGRangesFromDataFrame(frags)

infiles <- list.files("bam", "bam$", full.names = TRUE)
out <- "rds/counts_with_blind.rds"

nms <- gsub(".bam", "", basename(infiles), fixed = TRUE)

lines <- tstrsplit(nms, "_", keep = 2)[[1]]
trts <- str_extract(nms, "unt|DMSO_\\d+h|dTAG13_\\d+h|IAA_\\d+h\\d+")
reps <- str_extract(nms, "rep\\d")
vps <- tstrsplit(nms, "\\.", keep = 2)[[1]]

meta <- data.table(
  id = nms,
  sample = paste(lines, trts, vps, reps, sep = "_"),
  line = factor(lines, levels = unique(lines)[c(1, 2, 4, 3, 5)]),
  trt = factor(trts, levels = unique(trts)[c(2, 3, 1, 4)]),
  vp = factor(vps, levels = unique(vps)[c(4:5, 3, 1:2)]),
  repl = as.factor(reps)
)
meta <- as(meta, "DataFrame")
rownames(meta) <- names(infiles) <- meta$sample

mat <- bplapply(infiles, function(bam) {
  
  message(paste0("Counting ", bam))
  
  gr <- GRanges(readGAlignments(bam))
  oo <- findOverlaps(frags, gr)
  valid <-
    start(frags[queryHits(oo)]) == start(gr[subjectHits(oo)]) |
    end(frags[queryHits(oo)]) == end(gr[subjectHits(oo)])
  oo <- oo[valid]
  
  freqs <- as.data.table(table(queryHits(oo)))
  freqs$V1 <- as.numeric(freqs$V1)
  
  cts <- rep(0, length(frags))
  cts[freqs$V1] <- freqs$N
  
  cts
  
}, BPPARAM = MulticoreParam(pmin(length(infiles), 30)))

mat <- do.call(cbind, mat)

se <- SummarizedExperiment(assays = list(counts = mat),
                           rowRanges = frags,
                           colData = meta)

message(paste0("Writing object: ", out))
saveRDS(se, out)
