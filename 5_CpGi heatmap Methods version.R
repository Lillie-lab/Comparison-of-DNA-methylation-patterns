####import data#####

library(BiocManager)
library("methylKit")
# Annotation package
library("genomation")
library("GenomicRanges")
library('data.table')
library(ggplot2)
library(reshape2)
library(dplyr)
library(GenomicRanges)
#BiocManager::install("regioneR")
library(regioneR)
library("gridExtra")
library(stringr)
library(ggrepel)
library(tidyr)

#pac Bio#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
pb.gr<-readRDS("pb.gr.rds")
pb.gr

#WGBS tail#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_WGBS_tail<-readRDS("meth_WGBS_tail.gr.rds")
meth_WGBS_tail

#WGBS blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_WGBS_blood<-readRDS("meth_WGBS_blood.gr.rds")
meth_WGBS_blood

#RRBS blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_RRBS_blood<-readRDS("meth_RRBS_blood.gr.rds")
meth_RRBS_blood

#RRBS tail#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_RRBS_tail<-readRDS("meth_RRBS_tail.gr.rds")
meth_RRBS_tail


#Repeats####
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
rm.gr<-readRDS("rm.gr.rds")
rm.gr
# repeat.gr: only Simple_repeat and Low_complexity
repeat.gr <- rm.gr[mcols(rm.gr)$Order %in% c("Simple_repeat", "Low_complexity")]
repeat.gr
# TE.gr: everything else
TE.gr <- rm.gr[!(mcols(rm.gr)$Order %in% c("Simple_repeat", "Low_complexity"))]
TE.gr

######filter for 225 sv #####

TE.gr<- TE.gr[TE.gr$sw > 225]
TE.gr

######filtering for Order#####


major_classes <- c("DNA", "LINE", "LTR", "SINE", "Unknown")

TE.gr <- TE.gr[mcols(TE.gr)$Order %in% major_classes]

table(TE.gr$Order)

#Genome####
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/")
# sand lizard annotations
gff <- read.delim("GCF_009819535.1_rLacAgi1.pri_genomic.gff", fill=TRUE, comment.char="#", header=F)
head(gff)
# fixing some columns/names
names(gff) <- c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attribute")

gff.genes <- gff[gff$feature == "gene",]
gff.genes$genename <- gsub(".*-", "", gsub(";.*", "", gff.genes$attribute))
gff.genes$GeneID <- gsub(";.*.", "", gsub(".*GeneID:", "", gff.genes$attribute))
gff.genes$biotype <-  gsub("=.*.", "", gsub(".*gene_biotype=", "", gff.genes$attribute))

# make GRange for annotations:
gff.genes.gr <- toGRanges(gff.genes[,c(1, 4, 5,7, 10)])
gff.genes.gr <- GRanges(
  seqnames = gff.genes$chr,
  ranges   = IRanges(start = gff.genes$start, end = gff.genes$end),
  strand   = gff.genes$strand,
  gene_id  = gff.genes$GeneID,
  gene_name= gff.genes$genename,
  biotype  = gff.genes$biotype
)
gff.genes.gr


gff.genes.gr <- gff.genes.gr[gff.genes.gr$biotype == "protein_coding"]

gff.genes.gr


######filter for LOC genes #####

gff.genes.gr <- gff.genes.gr[!grepl("LOC", gff.genes.gr$gene_name)]
gff.genes.gr

gff.genes.gr <- gff.genes.gr[!grepl("^[0-9]+$", gff.genes.gr$gene_name)]
gff.genes.gr


gff.gene.bodies.gr<-gff.genes.gr
gff.gene.bodies.gr
summary(gff.gene.bodies.gr@strand@values)
gff.gene.bodies.gr<-resize(gff.gene.bodies.gr, width = pmax(width(gff.gene.bodies.gr) - 50, 0), fix = "end")
gff.gene.bodies.gr
##need to figure out how to shift the start of the gene body down by
##50bp to remove TSS region


# TSS window (-300 to +300)
gff.genes.TSS.gr <- promoters(gff.genes.gr, upstream = 50, downstream = 50)
gff.genes.TSS.gr
# Full promoter (-2000 to 0 relative to TSS)
gff.genes.promoters.gr <- promoters(gff.genes.TSS.gr, upstream = 2700, downstream = 0)
gff.genes.promoters.gr

gff.genes.5000.TSS.5000.gr <- promoters(gff.genes.gr, upstream = 5000, downstream = 5000)
gff.genes.5000.TSS.5000.gr
#

####CpG islands from EMBOSS cpgplot function####
library(stringr)

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/genome")
#generated with EMBOSS software By default, cpgplot defines a CpG island as a region where, over an average of 10 windows and not less than 200 bases, the calculated (%G + %C) content is over 50% and the calculated Observed/Expected ratio is over 0.6. These conditions can be modified by setting the values of the appropriate parameters.

# Read the file
lines <- readLines("EMBOSS CpG island outfile.txt")

# Find chromosome lines (e.g. "NC_046312.1 from 1 to 133750839")
chrom_lines <- grep("^\\w+\\.\\d+ from", lines)

# Initialize vectors
seqnames <- c()
starts <- c()
ends <- c()

# Loop over each chromosome block
for (i in seq_along(chrom_lines)) {
  chr_line <- lines[chrom_lines[i]]
  chr_name <- str_extract(chr_line, "^\\w+\\.\\d+")
  
  # Define the range of lines for this chromosome block
  start_line <- chrom_lines[i] + 4  # Skip the header (assumes fixed layout)
  end_line <- ifelse(i < length(chrom_lines), chrom_lines[i+1] - 1, length(lines))
  
  block <- lines[start_line:end_line]
  
  # Extract island coordinates
  matches <- str_match(block, "Length\\s+\\d+\\s+\\((\\d+)\\.\\.(\\d+)\\)")
  valid <- complete.cases(matches)
  
  if (any(valid)) {
    starts <- c(starts, as.numeric(matches[valid, 2]))
    ends   <- c(ends, as.numeric(matches[valid, 3]))
    seqnames <- c(seqnames, rep(chr_name, sum(valid)))
  }
}

# Create GRanges object
cpg_islands.gr <- GRanges(seqnames = seqnames,
                          ranges = IRanges(start = starts, end = ends),
                          strand = "*")

###CpG island shores and shelves####
cpg_islands.gr
summary(cpg_islands.gr@ranges@width)

#fix the width to 8200#
# Combine and clean up
cpg_islands_up_down.gr <- resize(
  cpg_islands.gr,
  width = 8200,  
  fix = "center",
  ignore.strand = TRUE
)
summary(cpg_islands_up_down.gr@ranges@width)


####CpG islands####
library(genomation)
#pac Bio#
summary(cpg_islands_up_down.gr@ranges@width)
pacbio_cpg_islands<-subsetByOverlaps(pb.gr, cpg_islands_up_down.gr)

# Convert methylBase object to GRanges
pacbio_cpg_islands <- as(pacbio_cpg_islands, "GRanges")
pacbio_cpg_islands

#WGBS#
cpg_islands_up_down.gr
meth_WGBS_tail_cpg_islands<-subsetByOverlaps(meth_WGBS_tail, cpg_islands_up_down.gr)

# Convert methylBase object to GRanges
meth_WGBS_tail_cpg_islands <- as(meth_WGBS_tail_cpg_islands, "GRanges")
meth_WGBS_tail_cpg_islands

#WGBS blood#
cpg_islands_up_down.gr
WGBS_blood_cpg_islands<-subsetByOverlaps(meth_WGBS_blood, cpg_islands_up_down.gr)

# Convert methylBase object to GRanges
WGBS_blood_cpg_islands <- as(WGBS_blood_cpg_islands, "GRanges")
WGBS_blood_cpg_islands

#RRBS_tail#
cpg_islands_up_down.gr
meth_RRBS_tail_cpg_islands<-subsetByOverlaps(meth_RRBS_tail, cpg_islands_up_down.gr)

# Convert methylBase object to GRanges
meth_RRBS_tail_cpg_islands <- as(meth_RRBS_tail_cpg_islands, "GRanges")
meth_RRBS_tail_cpg_islands

#RRBS_blood#
cpg_islands_up_down.gr
meth_RRBS_blood_cpg_islands<-subsetByOverlaps(meth_RRBS_blood, cpg_islands_up_down.gr)

# Convert methylBase object to GRanges
meth_RRBS_blood_cpg_islands <- as(meth_RRBS_blood_cpg_islands, "GRanges")
meth_RRBS_blood_cpg_islands

# ============================
# CpG islands: With TSS / Without TSS
# ============================

# CpG islands overlapping at least one TSS
CpGi_with_TSS_idx <- which(
  countOverlaps(cpg_islands.gr, gff.genes.TSS.gr) > 0
)

# CpG islands with no TSS overlap
CpGi_without_TSS_idx <- which(
  countOverlaps(cpg_islands.gr, gff.genes.TSS.gr) == 0
)

# ============================
# Sanity checks
# ============================

length(intersect(CpGi_with_TSS_idx, CpGi_without_TSS_idx))  # should be 0

message(sprintf(
  "With TSS: %d CpG islands",
  length(CpGi_with_TSS_idx)
))

message(sprintf(
  "Without TSS: %d CpG islands",
  length(CpGi_without_TSS_idx)
))

message(sprintf(
  "Total CpG islands: %d",
  length(CpGi_with_TSS_idx) + length(CpGi_without_TSS_idx)
))

# ============================
# Colours
# ============================

Bluish_green   <- "#009E73"
Reddish_purple <- "#CC79A7"

TSS_cols <- c(Bluish_green, Reddish_purple)

# ============================
# Input datasets
# ============================

datasets <- list(
  "Pac Bio"    = pacbio_cpg_islands,
  "WGBS tail"  = meth_WGBS_tail_cpg_islands,
  "WGBS blood" = WGBS_blood_cpg_islands,
  "RRBS tail"  = meth_RRBS_tail_cpg_islands,
  "RRBS blood" = meth_RRBS_blood_cpg_islands
)

# ============================
# Build matrices
# ============================

combined_matrix <- ScoreMatrixList(
  target = datasets,
  windows = cpg_islands_up_down.gr,
  bin.op = "mean",
  bin.num = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)

matrix_intersect <- intersectScoreMatrixList(
  combined_matrix,
  reorder = FALSE
)

# ============================
# Plot
# ============================

dev.new(width = 12, height = 8)

multiHeatMatrix(
  matrix_intersect,
  xcoords = -10:10,
  matrix.main = names(datasets),
  xlab = "Methylation around CpG islands",
  group = list(
    "With TSS" = CpGi_with_TSS_idx,
    "Without TSS" = CpGi_without_TSS_idx
  ),
  group.col = TSS_cols,
  winsorize = c(0, 99),
  common.scale = TRUE,
  col = colorRampPalette(
    c("navy", "gold2", "goldenrod")
  )(50)
)


#generating line plots for the top of figure

CpGi_TSS_with_TE<-cpg_islands_up_down.gr[CpGi_TSS_TE_idx]
CpGi_TSS_with_TE
CpGi_TSS_with_repeats<-cpg_islands_up_down.gr[CpGi_TSS_repeat_idx]
CpGi_TSS_with_repeats
CpGi_TSS_without_repeats<-cpg_islands_up_down.gr[CpGi_TSS_idx]
CpGi_TSS_without_repeats
CpGi_no_TSS_with_TE<-cpg_islands_up_down.gr[CpGi_no_TSS_TE_idx]
CpGi_no_TSS_with_TE
CpGi_no_TSS_with_repeats<-cpg_islands_up_down.gr[CpGi_no_TSS_repeat_idx]
CpGi_no_TSS_with_repeats
CpGi_no_TSS_without_repeats<-cpg_islands_up_down.gr[CpGi_no_TSS_idx]
CpGi_no_TSS_without_repeats


#PacBio
pacbio_cpg_islands_TSS         <- subsetByOverlaps(pacbio_cpg_islands, CpGi_TSS_without_repeats)
pacbio_cpg_islands_TSS_rep     <- subsetByOverlaps(pacbio_cpg_islands, CpGi_TSS_with_repeats)
pacbio_cpg_islands_TSS_TE      <- subsetByOverlaps(pacbio_cpg_islands, CpGi_TSS_with_TE)
pacbio_cpg_islands_no_TSS <- subsetByOverlaps(pacbio_cpg_islands, CpGi_no_TSS_without_repeats)
pacbio_cpg_islands_no_TSS_rep  <- subsetByOverlaps(pacbio_cpg_islands, CpGi_no_TSS_with_repeats)
pacbio_cpg_islands_no_TSS_TE   <- subsetByOverlaps(pacbio_cpg_islands, CpGi_no_TSS_with_TE)

list_pacbio_cpgi <- list(
  "With TSS"                = pacbio_cpg_islands_TSS,
  "With TSS with repeat"     = pacbio_cpg_islands_TSS_rep,
  "With TSS with TE"         = pacbio_cpg_islands_TSS_TE,
  "Without TSS"  = pacbio_cpg_islands_no_TSS,
  "Without TSS with repeat" = pacbio_cpg_islands_no_TSS_rep,
  "Without TSS with TE"     = pacbio_cpg_islands_no_TSS_TE
)

combined_matrix_pacbio<-ScoreMatrixList(target = list_pacbio_cpgi,
                                        windows =  cpg_islands_up_down.gr,
                                        bin.op = "mean",
                                        bin.num = 21,
                                        weight.col = "score",
                                        strand.aware =FALSE,
                                        is.noCovNA = TRUE)


setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/figures/Figure 4 CpGi heatmap/RDS")
saveRDS(combined_matrix_pacbio, file = "combined_matrix_pacbio.rds")
combined_matrix_pacbio <- readRDS("combined_matrix_pacbio.rds")

#WGBS
WGBS_tail_cpg_islands_TSS         <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_TSS_without_repeats)
WGBS_tail_cpg_islands_TSS_rep     <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_TSS_with_repeats)
WGBS_tail_cpg_islands_TSS_TE      <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_TSS_with_TE)
WGBS_tail_cpg_islands_no_TSS <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_no_TSS_without_repeats)
WGBS_tail_cpg_islands_no_TSS_rep  <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_no_TSS_with_repeats)
WGBS_tail_cpg_islands_no_TSS_TE   <- subsetByOverlaps(meth_WGBS_tail_cpg_islands, CpGi_no_TSS_with_TE)

list_WGBS_tail_cpgi <- list(
  "With TSS"                = WGBS_tail_cpg_islands_TSS,
  "With TSS with repeat"     = WGBS_tail_cpg_islands_TSS_rep,
  "With TSS with TE"         = WGBS_tail_cpg_islands_TSS_TE,
  "Without TSS"  = WGBS_tail_cpg_islands_no_TSS,
  "Without TSS with repeat" = WGBS_tail_cpg_islands_no_TSS_rep,
  "Without TSS with TE"     = WGBS_tail_cpg_islands_no_TSS_TE
)


combined_matrix_WGBS_tail<-ScoreMatrixList(target = list_WGBS_tail_cpgi,
                                      windows =  cpg_islands_up_down.gr,
                                      bin.op = "mean",
                                      bin.num = 21,
                                      weight.col = "score",
                                      strand.aware =FALSE,
                                      is.noCovNA = TRUE)

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/figures/Figure 4 CpGi heatmap/RDS")
saveRDS(combined_matrix_WGBS_tail, file = "combined_matrix_WGBS_tail.rds")
combined_matrix_WGBS_tail <- readRDS("combined_matrix_WGBS_tail.rds")

#WGBS_blood
WGBS_blood_cpg_islands_TSS         <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_TSS_without_repeats)
WGBS_blood_cpg_islands_TSS_rep     <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_TSS_with_repeats)
WGBS_blood_cpg_islands_TSS_TE      <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_TSS_with_TE)
WGBS_blood_cpg_islands_no_TSS <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_no_TSS_without_repeats)
WGBS_blood_cpg_islands_no_TSS_rep  <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_no_TSS_with_repeats)
WGBS_blood_cpg_islands_no_TSS_TE   <- subsetByOverlaps(WGBS_blood_cpg_islands, CpGi_no_TSS_with_TE)

list_WGBS_blood_cpgi <- list(
  "With TSS"                = WGBS_blood_cpg_islands_TSS,
  "With TSS with repeat"     = WGBS_blood_cpg_islands_TSS_rep,
  "With TSS with TE"         = WGBS_blood_cpg_islands_TSS_TE,
  "Without TSS"  = WGBS_blood_cpg_islands_no_TSS,
  "Without TSS with repeat" = WGBS_blood_cpg_islands_no_TSS_rep,
  "Without TSS with TE"     = WGBS_blood_cpg_islands_no_TSS_TE
)


combined_matrix_WGBS_blood<-ScoreMatrixList(target = list_WGBS_blood_cpgi,
                                            windows =  cpg_islands_up_down.gr,
                                            bin.op = "mean",
                                            bin.num = 21,
                                            weight.col = "score",
                                            strand.aware =FALSE,
                                            is.noCovNA = TRUE)


setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/figures/Figure 4 CpGi heatmap/RDS")
saveRDS(combined_matrix_WGBS_blood, file = "combined_matrix_WGBS_blood.rds")
combined_matrix_WGBS_blood <- readRDS("combined_matrix_WGBS_blood.rds")

#meth_RRBS_tail
RRBS_tail_cpg_islands_TSS         <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_TSS_without_repeats)
RRBS_tail_cpg_islands_TSS_rep     <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_TSS_with_repeats)
RRBS_tail_cpg_islands_TSS_TE      <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_TSS_with_TE)
RRBS_tail_cpg_islands_no_TSS <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_no_TSS_without_repeats)
RRBS_tail_cpg_islands_no_TSS_rep  <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_no_TSS_with_repeats)
RRBS_tail_cpg_islands_no_TSS_TE   <- subsetByOverlaps(meth_RRBS_tail_cpg_islands, CpGi_no_TSS_with_TE)

list_RRBS_tail_cpgi <- list(
  "With TSS"                = RRBS_tail_cpg_islands_TSS,
  "With TSS with repeat"     = RRBS_tail_cpg_islands_TSS_rep,
  "With TSS with TE"         = RRBS_tail_cpg_islands_TSS_TE,
  "Without TSS"  = RRBS_tail_cpg_islands_no_TSS,
  "Without TSS with repeat" = RRBS_tail_cpg_islands_no_TSS_rep,
  "Without TSS with TE"     = RRBS_tail_cpg_islands_no_TSS_TE
)


combined_matrix_RRBS_tail<-ScoreMatrixList(target = list_RRBS_tail_cpgi,
                                            windows =  cpg_islands_up_down.gr,
                                            bin.op = "mean",
                                            bin.num = 21,
                                            weight.col = "score",
                                            strand.aware =FALSE,
                                            is.noCovNA = TRUE)


setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/figures/Figure 4 CpGi heatmap/RDS")
saveRDS(combined_matrix_RRBS_tail, file = "combined_matrix_RRBS_tail.rds")
combined_matrix_RRBS_tail <- readRDS("combined_matrix_RRBS_tail.rds")

#meth_RRBS_blood
RRBS_blood_cpg_islands_TSS         <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_TSS_without_repeats)
RRBS_blood_cpg_islands_TSS_rep     <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_TSS_with_repeats)
RRBS_blood_cpg_islands_TSS_TE      <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_TSS_with_TE)
RRBS_blood_cpg_islands_no_TSS <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_no_TSS_without_repeats)
RRBS_blood_cpg_islands_no_TSS_rep  <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_no_TSS_with_repeats)
RRBS_blood_cpg_islands_no_TSS_TE   <- subsetByOverlaps(meth_RRBS_blood_cpg_islands, CpGi_no_TSS_with_TE)

list_RRBS_blood_cpgi <- list(
  "With TSS"                = RRBS_blood_cpg_islands_TSS,
  "With TSS with repeat"     = RRBS_blood_cpg_islands_TSS_rep,
  "With TSS with TE"         = RRBS_blood_cpg_islands_TSS_TE,
  "Without TSS"  = RRBS_blood_cpg_islands_no_TSS,
  "Without TSS with repeat" = RRBS_blood_cpg_islands_no_TSS_rep,
  "Without TSS with TE"     = RRBS_blood_cpg_islands_no_TSS_TE
)


combined_matrix_RRBS_blood<-ScoreMatrixList(target = list_RRBS_blood_cpgi,
                                      windows =  cpg_islands_up_down.gr,
                                      bin.op = "mean",
                                      bin.num = 21,
                                      weight.col = "score",
                                      strand.aware =FALSE,
                                      is.noCovNA = TRUE)


setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/figures/Figure 4 CpGi heatmap/RDS")
saveRDS(combined_matrix_RRBS_blood, file = "combined_matrix_RRBS_blood.rds")
#combined_matrix_RRBS_blood <- readRDS("combined_matrix_RRBS_blood.rds")

Bluish_green   <- "#009E73"
Reddish_purple <- "#CC79A7"

Bluish_green_light   <- alpha(Bluish_green,   0.6) 
Reddish_purple_light <- alpha(Reddish_purple, 0.6)

Bluish_green_lighter   <- alpha(Bluish_green,   0.3) 
Reddish_purple_lighter <- alpha(Reddish_purple, 0.3)

repeat_cols <- c(Bluish_green, Bluish_green_light,Bluish_green_lighter,
                 Reddish_purple, Reddish_purple_light,Reddish_purple_lighter)


dev.off()
par(mfrow = c(1,5))
# Plot average profile
plotMeta(combined_matrix_pacbio, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "Pac Bio",sub="", lwd=4, ylab= "Average methylation (%)",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2,
         cex.lab  = 1.5)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_WGBS_tail, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "WGBS tail",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_WGBS_blood, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "WGBS blood",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_RRBS_tail, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "RRBS tail",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_RRBS_blood, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "RRBS blood",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)


dev.off()
par(mfrow = c(1,1))
# Plot average profile
plotMeta(combined_matrix_pacbio, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "Pac Bio",sub="", lwd=4, ylab= "Average methylation (%)",xlab="",ylim = c(0,80),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = repeat_cols,
         dispersion.col =  adjustcolor(repeat_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)


# Legend outside plot (to the right)
legend("bottomright", inset = c(-0, 0), 
       legend = c(  "With TSS",
                    "With TSS & non-TE repeat",
                    "With TSS & TE",
                    "Without TSS",
                    "Without TSS with non-TE repeat",
                    "Without TSS with TE"
                    ), 
       col = repeat_cols, lwd = 2, bty = "n")

