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

#RNA-seq#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
RNA_data<-readRDS("expression_counts.rds")
RNA_data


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

##### filtering TE genes#####
hits <- findOverlaps(gff.genes.gr, TE.gr)

overlap_width <- width(pintersect(
  gff.genes.gr[queryHits(hits)],
  TE.gr[subjectHits(hits)]
))

gene_width <- width(gff.genes.gr[queryHits(hits)])

keep <- overlap_width / gene_width >= 0.50

TE_genes <- gff.genes.gr[unique(queryHits(hits)[keep])]
TE_genes

gff.genes.gr <- gff.genes.gr[!gff.genes.gr$gene_id %in% TE_genes$gene_id]

gff.genes.gr


#####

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



library(genomation)
#pac Bio#

gff.genes.5000.TSS.5000.gr
pacbio_5000_up_down<-subsetByOverlaps(pb.gr, gff.genes.5000.TSS.5000.gr)

# Convert methylBase object to GRanges
pacbio_5000_up_down <- as(pacbio_5000_up_down, "GRanges")
pacbio_5000_up_down 

#WGBS tail#
gff.genes.5000.TSS.5000.gr
meth_WGBS_tail_5000_up_down<-subsetByOverlaps(meth_WGBS_tail, gff.genes.5000.TSS.5000.gr)

# Convert methylBase object to GRanges
meth_WGBS_tail_5000_up_down <- as(meth_WGBS_tail_5000_up_down, "GRanges")
meth_WGBS_tail_5000_up_down 

#WGBS blood#
gff.genes.5000.TSS.5000.gr
meth_WGBS_blood_5000_up_down<-subsetByOverlaps(meth_WGBS_blood, gff.genes.5000.TSS.5000.gr)

# Convert methylBase object to GRanges
meth_WGBS_blood_5000_up_down <- as(meth_WGBS_blood_5000_up_down, "GRanges")
meth_WGBS_blood_5000_up_down 

#RRBS tail#
gff.genes.5000.TSS.5000.gr
meth_RRBS_tail_5000_up_down<-subsetByOverlaps(meth_RRBS_tail, gff.genes.5000.TSS.5000.gr)

# Convert methylBase object to GRanges
meth_RRBS_tail_5000_up_down <- as(meth_RRBS_tail_5000_up_down, "GRanges")
meth_RRBS_tail_5000_up_down 


#RRBS blood#
gff.genes.5000.TSS.5000.gr
meth_RRBS_blood_5000_up_down<-subsetByOverlaps(meth_RRBS_blood, gff.genes.5000.TSS.5000.gr)

# Convert methylBase object to GRanges
meth_RRBS_blood_5000_up_down <- as(meth_RRBS_blood_5000_up_down, "GRanges")
meth_RRBS_blood_5000_up_down 


#gene expression#
gff.genes.2bp.gr<-promoters(gff.genes.TSS.gr,upstream = 2,downstream = 0)
gff.genes.2bp.gr
gene_anno <- as.data.frame(mcols(gff.genes.2bp.gr))
head(gene_anno)

# Create a data frame with expression scores
RNA_df <- data.frame(
  gene_name = rownames(RNA_data),
  z_score   = RNA_data$z_score,
  log_score = RNA_data$log_score,
  score =RNA_data$score,
  score_perecntage = RNA_data$score_perecntage
)

#  Match expression data to gene annotation by gene_name
common_genes <- intersect(gene_anno$gene_name, RNA_df$gene_name)

# Subset GFF to only those genes with expression data
expr_anno <- gff.genes.2bp.gr[gff.genes.2bp.gr$gene_name %in% common_genes]

#  Add the z_score (or log_score) as a metadata column called 'score'
expr_anno$score <- RNA_df$log_score[match(expr_anno$gene_name, RNA_df$gene_name)]

#  This is your expression GRanges object
RNA_expression_gr <- expr_anno

RNA_expression_gr
# ======================
# CpGi classification only
# ======================

is_cpgi <- countOverlaps(gff.genes.TSS.gr, cpg_islands.gr) > 0

TSS_cpgi_idx    <- which(is_cpgi)
TSS_no_cpgi_idx <- which(!is_cpgi)

# Sanity check
length(intersect(TSS_cpgi_idx, TSS_no_cpgi_idx))  # should be 0

message(sprintf("With CpGi: %d TSS", length(TSS_cpgi_idx)))
message(sprintf("Without CpGi: %d TSS", length(TSS_no_cpgi_idx)))

Sky_Blue  <- "#56B4E9"
Vermillion <- "#D55E00"

CpG_island_cols <- c(Sky_Blue, Vermillion)

list <- list(
  "Pac Bio" = pacbio_5000_up_down,
  "WGBS tail" = meth_WGBS_tail_5000_up_down,
  "WGBS blood" = meth_WGBS_blood_5000_up_down,
  "RRBS tail" = meth_RRBS_tail_5000_up_down,
  "RRBS blood" = meth_RRBS_blood_5000_up_down
)


combined_matrix <- ScoreMatrixList(
  target = list,
  windows = gff.genes.5000.TSS.5000.gr,
  bin.num = 21,
  strand.aware = TRUE,
  weight.col = "score",
  is.noCovNA = TRUE
)

matrix_intersect <- intersectScoreMatrixList(
  combined_matrix,
  reorder = FALSE
)

dev.new(width = 12, height = 8)

multiHeatMatrix(
  matrix_intersect,
  xcoords = -10:10,
  matrix.main = names(list),
  xlab = "Methylation around TSS",
  group = list(
    "With CpGi"    = TSS_cpgi_idx,
    "Without CpGi" = TSS_no_cpgi_idx
  ),
  group.col = CpG_island_cols,
  winsorize = c(0, 99),
  common.scale = TRUE,
  col = colorRampPalette(c("navy", "gold2", "goldenrod"))(50)
)


RNA_matrix <- ScoreMatrix(
  target = RNA_expression_gr,
  windows = gff.genes.2bp.gr,
  strand.aware = TRUE,
  weight.col = "score",   # your z_score or log_score
  is.noCovNA = TRUE
)

dev.new(width = 8, height = 6)

heatMatrix(
  RNA_matrix,
  xlab = "Expression (log counts) around TSS",
  group = list(
    "With CpG island"                = TSS_cpgi_no_repeat_idx,
    "With CpG island and repeat"     = TSS_cpgi_repeat_idx,
    "With CpG island and TE"         = TSS_cpgi_TE_idx,
    "Without CpG island and repeat"  = TSS_no_cpgi_no_repeat_idx,
    "Without CpG island with repeat" = TSS_no_cpgi_repeat_idx,
    "Without CpG island with TE"     = TSS_no_cpgi_TE_idx
  ),
  group.col = CpG_island_cols,  # same colors for groups
  winsorize = c(0, 99),
  col = colorRampPalette(c("lightblue","#FF6A6A"))(50) # good for z-scores
)


###### meta plots#####

TSS_cpg_islands_with_TE<-gff.genes.5000.TSS.5000.gr[TSS_cpgi_TE_idx]
TSS_cpg_islands_with_TE
TSS_cpg_islands_with_repeats<-gff.genes.5000.TSS.5000.gr[TSS_cpgi_repeat_idx]
TSS_cpg_islands_with_repeats
TSS_cpg_islands_without_repeats<-gff.genes.5000.TSS.5000.gr[TSS_cpgi_no_repeat_idx]
TSS_cpg_islands_without_repeats
TSS_no_cpg_islands_with_TE<-gff.genes.5000.TSS.5000.gr[TSS_no_cpgi_TE_idx]
TSS_no_cpg_islands_with_TE
TSS_no_cpg_islands_with_repeats<-gff.genes.5000.TSS.5000.gr[TSS_no_cpgi_repeat_idx]
TSS_no_cpg_islands_with_repeats
TSS_no_cpg_islands_without_repeats<-gff.genes.5000.TSS.5000.gr[TSS_no_cpgi_no_repeat_idx]
TSS_no_cpg_islands_without_repeats


#PacBio
pacbio_5000_up_down_cpgi         <- subsetByOverlaps(pacbio_5000_up_down, TSS_cpg_islands_without_repeats)
pacbio_5000_up_down_cpgi_rep     <- subsetByOverlaps(pacbio_5000_up_down, TSS_cpg_islands_with_repeats)
pacbio_5000_up_down_cpgi_TE      <- subsetByOverlaps(pacbio_5000_up_down, TSS_cpg_islands_with_TE)
pacbio_5000_up_down_no_cpgi_no_rep <- subsetByOverlaps(pacbio_5000_up_down, TSS_no_cpg_islands_without_repeats)
pacbio_5000_up_down_no_cpgi_rep  <- subsetByOverlaps(pacbio_5000_up_down, TSS_no_cpg_islands_with_repeats)
pacbio_5000_up_down_no_cpgi_TE   <- subsetByOverlaps(pacbio_5000_up_down, TSS_no_cpg_islands_with_TE)

list_pacbio_TSS <- list(
  "With CpG island"                = pacbio_5000_up_down_cpgi,
  "With CpG island and repeat"     = pacbio_5000_up_down_cpgi_rep,
  "With CpG island and TE"         = pacbio_5000_up_down_cpgi_TE,
  "Without CpG island and repeat"  = pacbio_5000_up_down_no_cpgi_no_rep,
  "Without CpG island with repeat" = pacbio_5000_up_down_no_cpgi_rep,
  "Without CpG island with TE"     = pacbio_5000_up_down_no_cpgi_TE
)

combined_matrix_pacbio <- ScoreMatrixList(
  target     = list_pacbio_TSS,
  windows    = gff.genes.5000.TSS.5000.gr,
  bin.op     = "mean",
  bin.num    = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)


#WGBS
meth_WGBS_tail_5000_up_down_cpgi         <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_cpg_islands_without_repeats)
meth_WGBS_tail_5000_up_down_cpgi_rep     <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_cpg_islands_with_repeats)
meth_WGBS_tail_5000_up_down_cpgi_TE      <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_cpg_islands_with_TE)
meth_WGBS_tail_5000_up_down_no_cpgi_no_rep <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_no_cpg_islands_without_repeats)
meth_WGBS_tail_5000_up_down_no_cpgi_rep  <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_no_cpg_islands_with_repeats)
meth_WGBS_tail_5000_up_down_no_cpgi_TE   <- subsetByOverlaps(meth_WGBS_tail_5000_up_down, TSS_no_cpg_islands_with_TE)

list_meth_WGBS_tail_TSS <- list(
  "With CpG island"                = meth_WGBS_tail_5000_up_down_cpgi,
  "With CpG island and repeat"     = meth_WGBS_tail_5000_up_down_cpgi_rep,
  "With CpG island and TE"         = meth_WGBS_tail_5000_up_down_cpgi_TE,
  "Without CpG island and repeat"  = meth_WGBS_tail_5000_up_down_no_cpgi_no_rep,
  "Without CpG island with repeat" = meth_WGBS_tail_5000_up_down_no_cpgi_rep,
  "Without CpG island with TE"     = meth_WGBS_tail_5000_up_down_no_cpgi_TE
)

combined_matrix_meth_WGBS_tail <- ScoreMatrixList(
  target     = list_meth_WGBS_tail_TSS,
  windows    = gff.genes.5000.TSS.5000.gr,
  bin.op     = "mean",
  bin.num    = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)

#WGBS blood
meth_WGBS_blood_5000_up_down_cpgi         <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_cpg_islands_without_repeats)
meth_WGBS_blood_5000_up_down_cpgi_rep     <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_cpg_islands_with_repeats)
meth_WGBS_blood_5000_up_down_cpgi_TE      <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_cpg_islands_with_TE)
meth_WGBS_blood_5000_up_down_no_cpgi_no_rep <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_no_cpg_islands_without_repeats)
meth_WGBS_blood_5000_up_down_no_cpgi_rep  <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_no_cpg_islands_with_repeats)
meth_WGBS_blood_5000_up_down_no_cpgi_TE   <- subsetByOverlaps(meth_WGBS_blood_5000_up_down, TSS_no_cpg_islands_with_TE)

list_meth_WGBS_blood_TSS <- list(
  "With CpG island"                = meth_WGBS_blood_5000_up_down_cpgi,
  "With CpG island and repeat"     = meth_WGBS_blood_5000_up_down_cpgi_rep,
  "With CpG island and TE"         = meth_WGBS_blood_5000_up_down_cpgi_TE,
  "Without CpG island and repeat"  = meth_WGBS_blood_5000_up_down_no_cpgi_no_rep,
  "Without CpG island with repeat" = meth_WGBS_blood_5000_up_down_no_cpgi_rep,
  "Without CpG island with TE"     = meth_WGBS_blood_5000_up_down_no_cpgi_TE
)

combined_matrix_meth_WGBS_blood <- ScoreMatrixList(
  target     = list_meth_WGBS_blood_TSS,
  windows    = gff.genes.5000.TSS.5000.gr,
  bin.op     = "mean",
  bin.num    = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)

#RRBS tail
meth_RRBS_tail_5000_up_down_cpgi         <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_cpg_islands_without_repeats)
meth_RRBS_tail_5000_up_down_cpgi_rep     <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_cpg_islands_with_repeats)
meth_RRBS_tail_5000_up_down_cpgi_TE      <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_cpg_islands_with_TE)
meth_RRBS_tail_5000_up_down_no_cpgi_no_rep <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_no_cpg_islands_without_repeats)
meth_RRBS_tail_5000_up_down_no_cpgi_rep  <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_no_cpg_islands_with_repeats)
meth_RRBS_tail_5000_up_down_no_cpgi_TE   <- subsetByOverlaps(meth_RRBS_tail_5000_up_down, TSS_no_cpg_islands_with_TE)

list_meth_RRBS_tail_TSS <- list(
  "With CpG island"                = meth_RRBS_tail_5000_up_down_cpgi,
  "With CpG island and repeat"     = meth_RRBS_tail_5000_up_down_cpgi_rep,
  "With CpG island and TE"         = meth_RRBS_tail_5000_up_down_cpgi_TE,
  "Without CpG island and repeat"  = meth_RRBS_tail_5000_up_down_no_cpgi_no_rep,
  "Without CpG island with repeat" = meth_RRBS_tail_5000_up_down_no_cpgi_rep,
  "Without CpG island with TE"     = meth_RRBS_tail_5000_up_down_no_cpgi_TE
)

combined_matrix_meth_RRBS_tail <- ScoreMatrixList(
  target     = list_meth_RRBS_tail_TSS,
  windows    = gff.genes.5000.TSS.5000.gr,
  bin.op     = "mean",
  bin.num    = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)


#RRBS blood
meth_RRBS_blood_5000_up_down_cpgi         <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_cpg_islands_without_repeats)
meth_RRBS_blood_5000_up_down_cpgi_rep     <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_cpg_islands_with_repeats)
meth_RRBS_blood_5000_up_down_cpgi_TE      <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_cpg_islands_with_TE)
meth_RRBS_blood_5000_up_down_no_cpgi_no_rep <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_no_cpg_islands_without_repeats)
meth_RRBS_blood_5000_up_down_no_cpgi_rep  <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_no_cpg_islands_with_repeats)
meth_RRBS_blood_5000_up_down_no_cpgi_TE   <- subsetByOverlaps(meth_RRBS_blood_5000_up_down, TSS_no_cpg_islands_with_TE)

list_meth_RRBS_blood_TSS <- list(
  "With CpG island"                = meth_RRBS_blood_5000_up_down_cpgi,
  "With CpG island and repeat"     = meth_RRBS_blood_5000_up_down_cpgi_rep,
  "With CpG island and TE"         = meth_RRBS_blood_5000_up_down_cpgi_TE,
  "Without CpG island and repeat"  = meth_RRBS_blood_5000_up_down_no_cpgi_no_rep,
  "Without CpG island with repeat" = meth_RRBS_blood_5000_up_down_no_cpgi_rep,
  "Without CpG island with TE"     = meth_RRBS_blood_5000_up_down_no_cpgi_TE
)

combined_matrix_meth_RRBS_blood <- ScoreMatrixList(
  target     = list_meth_RRBS_blood_TSS,
  windows    = gff.genes.5000.TSS.5000.gr,
  bin.op     = "mean",
  bin.num    = 21,
  weight.col = "score",
  strand.aware = FALSE,
  is.noCovNA = TRUE
)

Sky_Blue  <- "#56B4E9"  # Sky blue
Vermillion <- "#D55E00"   # Vermillion

Sky_Blue_light   <- alpha(Sky_Blue,   0.6)  # 60% opacity
Vermillion_light <- alpha(Vermillion, 0.6)

Sky_Blue_lighter   <- alpha(Sky_Blue,   0.3)  # 20% opacity
Vermillion_lighter <- alpha(Vermillion, 0.3)

CpG_island_cols <- c(Sky_Blue, Sky_Blue_light, Sky_Blue_lighter,
                     Vermillion, Vermillion_light, Vermillion_lighter)

dev.off()
par(mfrow = c(1,5))
# Plot average profile
plotMeta(combined_matrix_pacbio, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "Pac Bio",sub="", lwd=4, ylab= "Average methylation (%)",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = CpG_island_cols,
         dispersion.col =  adjustcolor(CpG_island_cols, alpha.f = 0.3),cex.main = 2,
         cex.lab  = 1.5)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_meth_WGBS_tail, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "WGBS tail",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = CpG_island_cols,
         dispersion.col =  adjustcolor(CpG_island_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_meth_WGBS_blood, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "WGBS blood",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = CpG_island_cols,
         dispersion.col =  adjustcolor(CpG_island_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

# Plot average profile
plotMeta(combined_matrix_meth_RRBS_tail, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "RRBS tail",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = CpG_island_cols,
         dispersion.col =  adjustcolor(CpG_island_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)


# Plot average profile
plotMeta(combined_matrix_meth_RRBS_blood, centralTend="mean", dispersion="se", winsorize=c(0,99), 
         main = "RRBS blood",sub="", lwd=4, ylab= "",xlab="",ylim = c(0,100),
         smoothfun=function(x) stats::lowess(x, f = 1/30),xaxt="n",line.col = CpG_island_cols,
         dispersion.col =  adjustcolor(CpG_island_cols, alpha.f = 0.3),cex.main = 2)
# Vertical dashed line at 0
abline(v = 10.5, lty = "dashed", col = "red", lwd = 1.5)

par(mfrow = c(1,1))
# Legend outside plot (to the right)
legend("bottomright", inset = c(0,0), 
       legend = c("With CpGi",
                  "With CpGi & non-TE repeat",
                  "With CpGi & TE",
                  "Without CpGi",
                  "Without CpGi with non-TE repeat",
                  "Without CpGi with TE"), 
       col = c(CpG_island_cols), lwd = 2, bty = "n")


