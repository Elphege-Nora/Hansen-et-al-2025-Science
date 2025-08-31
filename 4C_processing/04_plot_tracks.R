## Check if required packages are installed ------------------------------------
if (!require(BiocManager)) install.packages("BiocManager")
if (!require(GenomicRanges)) BiocManager::install("GenomicRanges")
if (!require(rtracklayer)) BiocManager::install("rtracklayer")
if (!require(ggplot2)) install.packages("ggplot2")
if (!require(ggh4x)) install.packages("ggh4x")
if (!require(patchwork)) install.packages("patchwork")

## Load required packages ------------------------------------------------------
library(GenomicRanges)
library(rtracklayer)
library(ggplot2)
library(patchwork)

## Set plot aesthetics ---------------------------------------------------------
theme_set(theme_grey())
theme_update(text = element_text(colour = "black"),
             line = element_line(colour = "black"),
             axis.line  = element_line(colour = "black"),
             axis.ticks = element_line(colour = "black"),
             axis.text  = element_text(colour = "black"),
             legend.key = element_blank(),
             legend.background = element_rect(colour = NA, fill = NA),
             panel.background = element_blank(),
             panel.grid.major = element_blank(),
             panel.grid.minor = element_blank(),
             plot.background  = element_blank(),
             strip.background = element_blank(),
             strip.text = element_text(colour = "black"))

## Define plotting function(s) -------------------------------------------------

plot_difference <- function(bw_dir, bw1, bw2, coords, fragments,
                            annots, ylim, col1, col2) {
  
  bw1 <- paste0(bw_dir, "/", bw1)
  bw2 <- paste0(bw_dir, "/", bw2)
  
  # Import bigwigs
  bw1 <- lapply(bw1, import.bw, as = "RleList", which = coords)
  bw2 <- lapply(bw2, import.bw, as = "RleList", which = coords)
  
  # Compute mean coverage in fragments within specified locus coordinates
  frags <- fragments[overlapsAny(fragments, coords)]
  avg1 <- sapply(bw1, function(x) mean(x[frags]))
  avg2 <- sapply(bw2, function(x) mean(x[frags]))
  
  # Average samples from the same condition (replicates)
  if (class(avg1)[1] == "matrix") avg1 <- rowMeans(avg1)
  if (class(avg2)[1] == "matrix") avg2 <- rowMeans(avg2)
  
  # Create data frames for plotting
  df <- cbind(as.data.frame(frags), avg1, avg2)
  anno_df <- as.data.frame(annots[overlapsAny(annots, coords)])
  
  # Plot difference ribbons and annotation rectangles
  ggplot(df, aes(x = (start + end)/2)) +
    geom_ribbon(aes(ymin = 0, ymax = pmin(avg1, avg2)), fill = "grey90") +
    ggh4x::stat_difference(aes(ymin = avg2, ymax = avg1)) +
    geom_rect(data = anno_df,
              aes(xmin = start, xmax = end, ymin = ylim[1], ymax = ylim[2]),
              fill = "black", alpha = 0.25) +
    scale_x_continuous(limits = c(start(coords), end(coords)),
                       oob = scales::squish,
                       expand = c(0, 0),
                       labels = function(x) x/1e6,
                       name = "Genomic coordinates (Mb)") +
    scale_y_continuous(limits = ylim,
                       oob = scales::squish,
                       expand = c(0, 0)) +
    scale_fill_manual(values = c(col1, col2),
                      name = "Difference")
}

plt_annots <- function(motifs, annots, coords) {
  
  # Get coordinates of annotations within the specified locus coordinates
  motif_df <- as.data.frame(motifs[overlapsAny(motifs, coords)])
  anno_df <- as.data.frame(annots[overlapsAny(annots, coords)])
  
  # Plot annotations as rectangles and CTCF motifs as triangles
  ggplot(NULL) +
    geom_segment(data = anno_df,
                 aes(x = start, xend = end, y = 0, yend = 0),
                 linewidth = 5, colour = "grey75") +
    geom_text(data = motif_df[motif_df$strand == "+", ],
              aes(x = (start + end)/2, y = 0, label = "▶"), size = 2.5) +
    geom_text(data = motif_df[motif_df$strand == "-", ],
              aes(x = (start + end)/2, y = 0, label = "◀"), size = 2.5) +
    scale_x_continuous(limits = c(start(coords), end(coords)),
                       name = NULL, breaks = NULL,
                       expand = c(0, 0)) +
    scale_y_continuous(name = NULL, breaks = NULL, expand = c(0, 0))
}

## Read annotations ------------------------------------------------------------

motifs <- "mm10_CTCF_peaks.bed"
motifs <- read.table(motifs, header = F)
motifs <- with(motifs, GRanges(V1, IRanges(V2, V3), strand = V6))

annots <- "mm10_annotations_Car2-Sox2.bed"
annots <- read.table(annots, header = F)
annots <- with(annots, GRanges(V1, IRanges(V2, V3)))

## Read fragment coordinates ---------------------------------------------------
fragments <- read.table(
  "fragments/DpnII_Csp6I/mm10_fragments.bed",
  sep = "\t", header = TRUE,
  colClasses = c("character", "numeric", "numeric", "character")
)
fragments <- makeGRangesFromDataFrame(fragments)

## Define the plotting region coordinates --------------------------------------
coords <- GRanges("chr3:34.5e6-34.9e6")

## Define bigwig paths for each condition to plot ------------------------------

# Set a bigwig directory
bw_dir <- "bigwig"

# Define one or more file names of samples in the bigwig directory for each of
# the two conditions to be compared. If multiple files are specified, they will
# be averaged before computing the difference plots. Here we are just plotting
# dTAG-13 24h vs DMSO as an example.
bw1 <- c("EA18-1_DMSO_24h_Sox2_promoter_rep1.bw",
         "EA18-1_DMSO_24h_Sox2_promoter_rep2.bw")
bw2 <- c("EA18-1_dTAG13_24h_Sox2_promoter_rep1.bw",
         "EA18-1_dTAG13_24h_Sox2_promoter_rep2.bw")

## Plot ------------------------------------------------------------------------

# Define y scale limits and plotting colours
ylim <- c(0, 2000)
col1 <- "plum4"
col2 <- "hotpink2"

# Plot 4C difference tracks
p1 <- plot_difference(bw_dir, bw1, bw2, coords, fragments,
                      annots, ylim, col1, col2)

# Plot annotations
p2 <- plt_annots(motifs, annots, coords)

# Merge plots
plt <- p2 / p1 + plot_layout(height = c(1, 5), guides = "collect")

# Save plot as pdf
ggsave(plot = plt, "difference_plot_example.pdf",
       width = 6, height = 2.4, device = cairo_pdf)
