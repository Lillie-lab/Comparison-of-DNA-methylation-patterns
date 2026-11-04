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
meth_WGBS_tail.gr<-readRDS("meth_WGBS_tail.gr.rds")
meth_WGBS_tail.gr

#WGBS blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_WGBS_blood.gr<-readRDS("meth_WGBS_blood.gr.rds")
meth_WGBS_blood.gr

#RRBS blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_RRBS_blood.gr<-readRDS("meth_RRBS_blood.gr.rds")
meth_RRBS_blood.gr

#RRBS tail#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
meth_RRBS_tail.gr<-readRDS("meth_RRBS_tail.gr.rds")
meth_RRBS_tail.gr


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
gff.genes.promoters.gr <- promoters(gff.genes.TSS.gr, upstream = 2950, downstream = 0)
gff.genes.promoters.gr

gff.genes.5000.TSS.5000.gr <- promoters(gff.genes.gr, upstream = 5000, downstream = 5000)
gff.genes.5000.TSS.5000.gr
#

#introns and exons

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")

gff.introns.gr <- readRDS("gff.introns.gr.rds")
gff.exons.gr <- readRDS("gff.exons.gr.rds")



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

#####filtering 5x######
pb.gr<- pb.gr[pb.gr$coverage > 5]
meth_WGBS_tail.gr<- meth_WGBS_tail.gr[meth_WGBS_tail.gr$coverage > 5]
meth_RRBS_tail.gr<- meth_RRBS_tail.gr[meth_RRBS_tail.gr$coverage > 5]
meth_WGBS_blood.gr<- meth_WGBS_blood.gr[meth_WGBS_blood.gr$coverage > 5]
meth_RRBS_blood.gr<- meth_RRBS_blood.gr[meth_RRBS_blood.gr$coverage > 5]

#####gene expression correlations ######
WGBS_blood_genes_5000 <- subsetByOverlaps(meth_WGBS_blood.gr, gff.genes.5000.TSS.5000.gr)
WGBS_blood_genes_5000 
pacbio_genes_5000 <- subsetByOverlaps(pb.gr, gff.genes.5000.TSS.5000.gr)
pacbio_genes_5000

# Find exact coordinate matches
hits <- findOverlaps(
  WGBS_blood_genes_5000,
  pacbio_genes_5000,
  type = "equal"
)

# Extract matched scores
wgbs_score <- WGBS_blood_genes_5000$score[queryHits(hits)]
pacbio_score <- pacbio_genes_5000$score[subjectHits(hits)]

# Correlation test
ct <- cor.test(
  wgbs_score,
  pacbio_score,
  method = "pearson",   # or "spearman"
  use = "complete.obs"
)

ct

###R2 correlation heatmap####
### R correlation heatmap ###
# Full script: pairwise R heatmap across genomic contexts with CpG counts
# Requirements: GenomicRanges, GenomicFeatures, dplyr, tidyr, pheatmap

library(GenomicRanges)
library(GenomicFeatures)
library(dplyr)
library(tidyr)
library(pheatmap)

# ---------- helper functions ----------
# merge_by_coord: returns a data.frame with score columns named score_A and score_B
merge_by_coord <- function(grA, grB, score_name_A = "score", score_name_B = "score") {
  dfA <- as.data.frame(mcols(grA))
  dfA$seqnames <- as.character(seqnames(grA))
  dfA$start    <- start(grA)
  dfA$end      <- end(grA)
  if (!score_name_A %in% colnames(dfA)) stop("score column ", score_name_A, " not found in grA")
  dfA <- dfA[, c("seqnames", "start", "end", score_name_A), drop = FALSE]
  names(dfA)[4] <- "score_A"
  
  dfB <- as.data.frame(mcols(grB))
  dfB$seqnames <- as.character(seqnames(grB))
  dfB$start    <- start(grB)
  dfB$end      <- end(grB)
  if (!score_name_B %in% colnames(dfB)) stop("score column ", score_name_B, " not found in grB")
  dfB <- dfB[, c("seqnames", "start", "end", score_name_B), drop = FALSE]
  names(dfB)[4] <- "score_B"
  
  merged <- inner_join(dfA, dfB, by = c("seqnames", "start", "end"))
  return(merged)
}

# safe R calculator: returns NA if insufficient or zero variance
calc_r <- function(df, colx = "score_A", coly = "score_B") {
  if (is.null(df) || nrow(df) < 3) return(NA_real_)
  x <- df[[colx]]
  y <- df[[coly]]
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3) return(NA_real_)
  if (var(x) == 0 || var(y) == 0) return(NA_real_)
  r <- cor(x, y, use = "complete.obs")
  return(r)
}


# ---------- prepare regions ----------
all_regions <- GenomicRanges::reduce(c(
  cpg_islands.gr,
  TE.gr,
  repeat.gr,
  gff.genes.TSS.gr,
  gff.genes.promoters.gr,
  gff.gene.bodies.gr,
  gff.exons.gr,
  gff.introns.gr
))
strand(all_regions) <- "*"

# infer approximate genome ranges
seqs <- seqlevels(pb.gr)
max_ends_per_seq <- sapply(seqs, function(s) {
  ends <- c()
  if (length(pb.gr[seqnames(pb.gr) == s]) > 0) ends <- c(ends, end(pb.gr[seqnames(pb.gr) == s]))
  if (length(cpg_islands.gr[seqnames(cpg_islands.gr) == s]) > 0) ends <- c(ends, end(cpg_islands.gr[seqnames(cpg_islands.gr) == s]))
  if (length(repeat.gr[seqnames(repeat.gr) == s]) > 0) ends <- c(ends, end(repeat.gr[seqnames(repeat.gr) == s]))
  if (length(TE.gr[seqnames(TE.gr) == s]) > 0) ends <- c(ends, end(TE.gr[seqnames(TE.gr) == s]))
  if (length(gff.genes.TSS.gr[seqnames(gff.genes.TSS.gr) == s]) > 0) ends <- c(ends, end(gff.genes.TSS.gr[seqnames(gff.genes.TSS.gr) == s]))
  if (length(gff.genes.promoters.gr[seqnames(gff.genes.promoters.gr) == s]) > 0) ends <- c(ends, end(gff.genes.promoters.gr[seqnames(gff.genes.promoters.gr) == s]))
  if (length(gff.gene.bodies.gr[seqnames(gff.gene.bodies.gr) == s]) > 0) ends <- c(ends, end(gff.gene.bodies.gr[seqnames(gff.gene.bodies.gr) == s]))
  if (length(gff.exons.gr[seqnames(gff.exons.gr) == s]) > 0) ends <- c(ends, end(gff.exons.gr[seqnames(gff.exons.gr) == s]))
  if (length(gff.introns.gr[seqnames(gff.introns.gr) == s]) > 0) ends <- c(ends, end(gff.introns.gr[seqnames(gff.introns.gr) == s]))
  if (length(ends) == 0) return(1L)
  return(max(ends, na.rm = TRUE))
})
genome_ranges <- GRanges(seqnames = seqs,
                         ranges = IRanges(start = 1, end = max_ends_per_seq))
strand(genome_ranges) <- "*"

# compute "other" regions
other_regions <- GenomicRanges::setdiff(genome_ranges, all_regions)
strand(other_regions) <- "*"

# ---------- define subsets ----------
# PacBio
pb_cpg_islands <- subsetByOverlaps(pb.gr, cpg_islands.gr)
pb_repeats     <- subsetByOverlaps(pb.gr, repeat.gr)
pb_TE          <- subsetByOverlaps(pb.gr, TE.gr)
pb_TSS         <- subsetByOverlaps(pb.gr, gff.genes.TSS.gr)
pb_promoter    <- subsetByOverlaps(pb.gr, gff.genes.promoters.gr)
pb_genebodies  <- subsetByOverlaps(pb.gr, gff.gene.bodies.gr)
pb_exons       <- subsetByOverlaps(pb.gr, gff.exons.gr)
pb_introns     <- subsetByOverlaps(pb.gr, gff.introns.gr)
pb_other       <- subsetByOverlaps(pb.gr, other_regions)

# WGBS_tail
WGBS_tail_cpg_islands <- subsetByOverlaps(meth_WGBS_tail.gr, cpg_islands.gr)
WGBS_tail_repeats     <- subsetByOverlaps(meth_WGBS_tail.gr, repeat.gr)
WGBS_tail_TE          <- subsetByOverlaps(meth_WGBS_tail.gr, TE.gr)
WGBS_tail_TSS         <- subsetByOverlaps(meth_WGBS_tail.gr, gff.genes.TSS.gr)
WGBS_tail_promoter    <- subsetByOverlaps(meth_WGBS_tail.gr, gff.genes.promoters.gr)
WGBS_tail_genebodies  <- subsetByOverlaps(meth_WGBS_tail.gr, gff.gene.bodies.gr)
WGBS_tail_exons       <- subsetByOverlaps(meth_WGBS_tail.gr, gff.exons.gr)
WGBS_tail_introns     <- subsetByOverlaps(meth_WGBS_tail.gr, gff.introns.gr)
WGBS_tail_other       <- subsetByOverlaps(meth_WGBS_tail.gr, other_regions)

# RRBS_tail
RRBS_tail_cpg_islands <- subsetByOverlaps(meth_RRBS_tail.gr, cpg_islands.gr)
RRBS_tail_repeats     <- subsetByOverlaps(meth_RRBS_tail.gr, repeat.gr)
RRBS_tail_TE          <- subsetByOverlaps(meth_RRBS_tail.gr, TE.gr)
RRBS_tail_TSS         <- subsetByOverlaps(meth_RRBS_tail.gr, gff.genes.TSS.gr)
RRBS_tail_promoter    <- subsetByOverlaps(meth_RRBS_tail.gr, gff.genes.promoters.gr)
RRBS_tail_genebodies  <- subsetByOverlaps(meth_RRBS_tail.gr, gff.gene.bodies.gr)
RRBS_tail_exons       <- subsetByOverlaps(meth_RRBS_tail.gr, gff.exons.gr)
RRBS_tail_introns     <- subsetByOverlaps(meth_RRBS_tail.gr, gff.introns.gr)
RRBS_tail_other       <- subsetByOverlaps(meth_RRBS_tail.gr, other_regions)

# WGBS_blood
WGBS_blood_cpg_islands <- subsetByOverlaps(meth_WGBS_blood.gr, cpg_islands.gr)
WGBS_blood_repeats     <- subsetByOverlaps(meth_WGBS_blood.gr, repeat.gr)
WGBS_blood_TE          <- subsetByOverlaps(meth_WGBS_blood.gr, TE.gr)
WGBS_blood_TSS         <- subsetByOverlaps(meth_WGBS_blood.gr, gff.genes.TSS.gr)
WGBS_blood_promoter    <- subsetByOverlaps(meth_WGBS_blood.gr, gff.genes.promoters.gr)
WGBS_blood_genebodies  <- subsetByOverlaps(meth_WGBS_blood.gr, gff.gene.bodies.gr)
WGBS_blood_exons       <- subsetByOverlaps(meth_WGBS_blood.gr, gff.exons.gr)
WGBS_blood_introns     <- subsetByOverlaps(meth_WGBS_blood.gr, gff.introns.gr)
WGBS_blood_other       <- subsetByOverlaps(meth_WGBS_blood.gr, other_regions)

# RRBS_blood
RRBS_blood_cpg_islands <- subsetByOverlaps(meth_RRBS_blood.gr, cpg_islands.gr)
RRBS_blood_repeats     <- subsetByOverlaps(meth_RRBS_blood.gr, repeat.gr)
RRBS_blood_TE          <- subsetByOverlaps(meth_RRBS_blood.gr, TE.gr)
RRBS_blood_TSS         <- subsetByOverlaps(meth_RRBS_blood.gr, gff.genes.TSS.gr)
RRBS_blood_promoter    <- subsetByOverlaps(meth_RRBS_blood.gr, gff.genes.promoters.gr)
RRBS_blood_genebodies  <- subsetByOverlaps(meth_RRBS_blood.gr, gff.gene.bodies.gr)
RRBS_blood_exons       <- subsetByOverlaps(meth_RRBS_blood.gr, gff.exons.gr)
RRBS_blood_introns     <- subsetByOverlaps(meth_RRBS_blood.gr, gff.introns.gr)
RRBS_blood_other       <- subsetByOverlaps(meth_RRBS_blood.gr, other_regions)

# ---------- merge + compute ----------
region_names <- c("CpG Islands", "non-TE repeats", "TE", "TSS", "Promoters",
                  "Gene Bodies", "Exons", "Introns", "Other")
cols <- c(region_names, "All CpGs")

PB_subsets <- list("CpG Islands" = pb_cpg_islands,
                   "non-TE repeats" = pb_repeats,
                   "TE" = pb_TE,
                   "TSS" =pb_TSS,
                   "Promoters" = pb_promoter,
                   "Gene Bodies" = pb_genebodies,
                   "Exons" = pb_exons,
                   "Introns" = pb_introns,
                   "Other" = pb_other,
                   "All CpGs" = pb.gr)

WGBS_tail_subsets <- list("CpG Islands" = WGBS_tail_cpg_islands,
                     "non-TE repeats" = WGBS_tail_repeats,
                     "TE" =WGBS_tail_TE,
                     "TSS" = WGBS_tail_TSS,
                     "Promoters" = WGBS_tail_promoter,
                     "Gene Bodies" = WGBS_tail_genebodies,
                     "Exons" = WGBS_tail_exons,
                     "Introns" = WGBS_tail_introns,
                     "Other" = WGBS_tail_other,
                     "All CpGs" = meth_WGBS_tail.gr)

RRBS_tail_subsets <- list("CpG Islands" = RRBS_tail_cpg_islands,
                           "non-TE repeats" = RRBS_tail_repeats,
                          "TE" = RRBS_tail_TE,
                          "TSS" = RRBS_tail_TSS,
                           "Promoters" = RRBS_tail_promoter,
                           "Gene Bodies" = RRBS_tail_genebodies,
                           "Exons" = RRBS_tail_exons,
                           "Introns" = RRBS_tail_introns,
                           "Other" = RRBS_tail_other,
                           "All CpGs" = meth_RRBS_tail.gr)

WGBS_blood_subsets <- list("CpG Islands" = WGBS_blood_cpg_islands,
                           "non-TE repeats" = WGBS_blood_repeats,
                           "TE" = WGBS_blood_TE,
                           "TSS" = WGBS_blood_TSS,
                           "Promoters" = WGBS_blood_promoter,
                           "Gene Bodies" = WGBS_blood_genebodies,
                           "Exons" = WGBS_blood_exons,
                           "Introns" = WGBS_blood_introns,
                           "Other" = WGBS_blood_other,
                           "All CpGs" = meth_WGBS_blood.gr)

RRBS_blood_subsets <- list("CpG Islands" = RRBS_blood_cpg_islands,
                     "non-TE repeats" = RRBS_blood_repeats,
                     "TE" = RRBS_blood_TE,
                     "TSS" = RRBS_blood_TSS,
                     "Promoters" = RRBS_blood_promoter,
                     "Gene Bodies" = RRBS_blood_genebodies,
                     "Exons" = RRBS_blood_exons,
                     "Introns" = RRBS_blood_introns,
                     "Other" = RRBS_blood_other,
                     "All CpGs" = meth_RRBS_blood.gr)

pairs <- list(
  "PacBio (tail) vs WGBS (tail)"   = list(A = PB_subsets, B = WGBS_tail_subsets),
  "WGBS (tail) vs RRBS (tail)"     = list(A = WGBS_tail_subsets, B = RRBS_tail_subsets),
  "PacBio (tail) vs RRBS (tail)"   = list(A = PB_subsets, B = RRBS_tail_subsets),
  "WGBS (blood) vs RRBS (blood)"     = list(A = WGBS_blood_subsets, B = RRBS_blood_subsets),
  "PacBio (tail) vs WGBS (blood)"     = list(A = PB_subsets, B = WGBS_blood_subsets),
  "WGBS (blood) vs WGBS (tail)"     = list(A = WGBS_blood_subsets, B = WGBS_tail_subsets),
  "RRBS (blood) vs RRBS (tail)"     = list(A = RRBS_blood_subsets, B = RRBS_tail_subsets)
  )

res_mat <- matrix(NA_real_, nrow = length(pairs), ncol = length(cols),
                  dimnames = list(names(pairs), cols))
n_mat <- matrix(NA_integer_, nrow = length(pairs), ncol = length(cols),
                dimnames = list(names(pairs), cols))

for (pair_name in names(pairs)) {
  A_subs <- pairs[[pair_name]]$A
  B_subs <- pairs[[pair_name]]$B
  
  for (reg in cols) {
    grA <- A_subs[[reg]]
    grB <- B_subs[[reg]]
    
    merged_df <- tryCatch(
      merge_by_coord(grA, grB, score_name_A = "score", score_name_B = "score"),
      error = function(e) NULL
    )
    
    res_mat[pair_name, reg] <- if (is.null(merged_df)) NA_real_ else calc_r(merged_df)
    n_mat[pair_name, reg]   <- if (is.null(merged_df)) 0L else nrow(merged_df)
    
    message(sprintf("[%s] %s: n=%s, R=%s",
                    pair_name, reg,
                    n_mat[pair_name, reg],
                    round(res_mat[pair_name, reg], 4)))
  }
}

# ---------- Plot heatmap ----------
# combine R and counts into labels (R on top, n below)
label_mat <- matrix("", nrow = nrow(res_mat), ncol = ncol(res_mat),
                    dimnames = dimnames(res_mat))
for (i in seq_len(nrow(res_mat))) {
  for (j in seq_len(ncol(res_mat))) {
    r <- res_mat[i, j]
    n <- n_mat[i, j]
    if (is.na(r)) {
      label_mat[i, j] <- sprintf("NA\n(%s)", n)
    } else {
      label_mat[i, j] <- sprintf("%.2f\n(%s)", r, n)
    }
  }
}

pheatmap(res_mat,
         display_numbers = label_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Correlation (R) heatmap: PacBio / WGBS / RRBS across genomic contexts",
         color = colorRampPalette(c("white","#FEE5D9","#FB6A4A" ))(50),
         breaks = seq(0.5, 1, length.out = 51),
         fontsize_number = 15,
         fontsize = 15)

#######with p-values for cor test####
# ---------------------------
# helpers
# ---------------------------
p_to_symbol <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "N.S."
  )
}

safe_cor_test_df <- function(df, colx = "score_A", coly = "score_B") {
  if (is.null(df) || nrow(df) < 3) return(list(r = NA, p = NA))
  
  x <- df[[colx]]
  y <- df[[coly]]
  
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  
  if (length(x) < 3) return(list(r = NA, p = NA))
  if (var(x) == 0 || var(y) == 0) return(list(r = NA, p = NA))
  
  ct <- cor.test(x, y, method = "pearson")
  list(r = unname(ct$estimate), p = ct$p.value)
}

# ---------------------------
# RESULT MATRICES
# ---------------------------
res_mat <- matrix(NA_real_, nrow = length(pairs), ncol = length(cols),
                  dimnames = list(names(pairs), cols))

p_mat <- matrix(NA_real_, nrow = length(pairs), ncol = length(cols),
                dimnames = list(names(pairs), cols))

n_mat <- matrix(NA_integer_, nrow = length(pairs), ncol = length(cols),
                dimnames = list(names(pairs), cols))

# ---------------------------
# MAIN LOOP
# ---------------------------
for (pair_name in names(pairs)) {
  
  A_subs <- pairs[[pair_name]]$A
  B_subs <- pairs[[pair_name]]$B
  
  for (reg in cols) {
    
    grA <- A_subs[[reg]]
    grB <- B_subs[[reg]]
    
    merged_df <- tryCatch(
      merge_by_coord(grA, grB),
      error = function(e) NULL
    )
    
    if (is.null(merged_df) || nrow(merged_df) < 3) {
      res_mat[pair_name, reg] <- NA
      p_mat[pair_name, reg] <- NA
      n_mat[pair_name, reg] <- 0
      next
    }
    
    ct <- safe_cor_test_df(merged_df)
    
    res_mat[pair_name, reg] <- ct$r
    p_mat[pair_name, reg] <- ct$p
    n_mat[pair_name, reg] <- nrow(merged_df)
    
    message(sprintf("[%s] %s: n=%s, R=%s, p=%s",
                    pair_name, reg,
                    n_mat[pair_name, reg],
                    round(ct$r, 3),
                    signif(ct$p, 3)))
  }
}

# ---------------------------
# LABEL MATRIX (R + STARS + N)
# ---------------------------
label_mat <- matrix("", nrow = nrow(res_mat), ncol = ncol(res_mat),
                    dimnames = dimnames(res_mat))

for (i in seq_len(nrow(res_mat))) {
  for (j in seq_len(ncol(res_mat))) {
    
    r <- res_mat[i, j]
    p <- p_mat[i, j]
    n <- n_mat[i, j]
    
    sig <- p_to_symbol(p)
    
    if (is.na(r)) {
      label_mat[i, j] <- sprintf("NA\n(%s)", n)
    } else {
      label_mat[i, j] <- sprintf("%.2f %s\n(%s)", r, sig, n)
    }
  }
}

# ---------------------------
# HEATMAP
# ---------------------------
pheatmap(res_mat,
         display_numbers = label_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Technology comparison: Pearson's R + significance across genomic contexts",
         color = colorRampPalette(c("white","#FEE5D9","#FB6A4A"))(50),
         breaks = seq(0.5, 1, length.out = 51),
         fontsize_number = 14,
         fontsize = 14)

pheatmap(
  res_mat,
  display_numbers = label_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Technology comparison: R + significance across genomic contexts",
  color = colorRampPalette(c("white","#FEE5D9","#FB6A4A"))(50),
  breaks = seq(0.5, 1, length.out = 51),
  fontsize_number = 14,
  fontsize = 14,
  legend = TRUE
)

######with p-values from lm#####

###############################
#### Linear model heatmap #####
###############################

library(pheatmap)

#-------------------------
# helper
#-------------------------

p_to_symbol <- function(p){
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ "N.S."
  )
}

feature_list <- list(
  "CpG Islands"   = cpg_islands.gr,
  "non-TE repeats"= repeat.gr,
  "TE"            = TE.gr,
  "TSS"           = gff.genes.TSS.gr,
  "Promoters"     = gff.genes.promoters.gr,
  "Gene Bodies"   = gff.gene.bodies.gr,
  "Exons"         = gff.exons.gr,
  "Introns"       = gff.introns.gr,
  "Other"         = other_regions
)

cols <- c(names(feature_list),"All CpGs")

res_mat <- matrix(NA,
                  nrow=length(pairs),
                  ncol=length(cols),
                  dimnames=list(names(pairs),cols))

p_mat <- res_mat

n_mat <- matrix(0,
                nrow=length(pairs),
                ncol=length(cols),
                dimnames=list(names(pairs),cols))

for(pair_name in names(pairs)){
  
  message(pair_name)
  
  ## merge ALL CpGs once
  merged_df <- merge_by_coord(
    pairs[[pair_name]]$A[["All CpGs"]],
    pairs[[pair_name]]$B[["All CpGs"]]
  )
  
  gr <- GRanges(
    seqnames=merged_df$seqnames,
    ranges=IRanges(merged_df$start, merged_df$end)
  )
  
  ## overall correlation
  ct <- cor.test(merged_df$score_A,
                 merged_df$score_B,
                 method="pearson")
  
  res_mat[pair_name,"All CpGs"] <- unname(ct$estimate)
  p_mat[pair_name,"All CpGs"] <- NA
  n_mat[pair_name,"All CpGs"] <- nrow(merged_df)
  
  ## genomic features
  for(feature in names(feature_list)){
    
    merged_df$inside <- overlapsAny(gr, feature_list[[feature]])
    
    n_mat[pair_name,feature] <- sum(merged_df$inside)
    
    if(length(unique(merged_df$inside))<2){
      next
    }
    
    fit <- lm(score_A ~ score_B*inside,
              data=merged_df)
    
    sm <- summary(fit)
    
    interaction_row <- grep(
      "score_B:insideTRUE",
      rownames(sm$coefficients)
    )
    
    if(length(interaction_row)==1){
      
      p_mat[pair_name,feature] <-
        sm$coefficients[interaction_row,"Pr(>|t|)"]
      
    }
    
    res_mat[pair_name,feature] <-
      cor(
        merged_df$score_A[merged_df$inside],
        merged_df$score_B[merged_df$inside],
        use="complete.obs"
      )
  }
}

############################
## labels
############################

label_mat <- matrix("",
                    nrow=nrow(res_mat),
                    ncol=ncol(res_mat),
                    dimnames=dimnames(res_mat))

for(i in 1:nrow(res_mat)){
  for(j in 1:ncol(res_mat)){
    
    r <- res_mat[i,j]
    n <- n_mat[i,j]
    p <- p_mat[i,j]
    
    if(colnames(res_mat)[j]=="All CpGs"){
      
      label_mat[i,j] <-
        sprintf("%.2f\n(%s)",r,n)
      
    }else{
      
      label_mat[i,j] <-
        sprintf("%.2f %s\n(%s)",
                r,
                p_to_symbol(p),
                n)
      
    }
  }
}

############################
## heatmap
############################

pheatmap(
  res_mat,
  display_numbers=label_mat,
  cluster_rows=FALSE,
  cluster_cols=FALSE,
  main="Technology comparison: Pearson's R with interaction model significance",
  color=colorRampPalette(c("white","#FEE5D9","#FB6A4A"))(50),
  breaks=seq(0.5,1,length.out=51),
  fontsize=14,
  fontsize_number=14
)

names(pairs)
length(pairs)

## fit model
fit <- lm(score_A ~ score_B * inside, data = merged_df)

sm <- summary(fit)

interaction_row <- grep(
  "score_B:insideTRUE",
  rownames(sm$coefficients)
)

ci <- confint(fit)

publication_results <- list()
k <- 1

for(pair_name in names(pairs)){
  
  message("Processing: ", pair_name)
  
  ## merge ALL CpGs once per pair
  merged_df <- merge_by_coord(
    pairs[[pair_name]]$A[["All CpGs"]],
    pairs[[pair_name]]$B[["All CpGs"]]
  )
  
  gr <- GRanges(
    seqnames = merged_df$seqnames,
    ranges   = IRanges(merged_df$start, merged_df$end)
  )
  
  ## overall correlation (optional reference)
  ct <- cor.test(
    merged_df$score_A,
    merged_df$score_B,
    method = "pearson"
  )
  
  for(feature in names(feature_list)){
    
    merged_df$inside <- overlapsAny(gr, feature_list[[feature]])
    
    n_inside <- sum(merged_df$inside)
    n_outside <- sum(!merged_df$inside)
    
    ## skip degenerate cases
    if(length(unique(merged_df$inside)) < 2 || n_inside == 0){
      next
    }
    
    fit <- lm(score_A ~ score_B * inside, data = merged_df)
    sm  <- summary(fit)
    ci  <- confint(fit)
    
    ## safer extraction of interaction term
    interaction_row <- grep("score_B:insideTRUE", rownames(sm$coefficients))
    
    ## defaults (in case not found)
    beta <- se <- tval <- pval <- ci_l <- ci_u <- NA
    
    if(length(interaction_row) == 1){
      beta <- sm$coefficients[interaction_row, "Estimate"]
      se   <- sm$coefficients[interaction_row, "Std. Error"]
      tval <- sm$coefficients[interaction_row, "t value"]
      pval <- sm$coefficients[interaction_row, "Pr(>|t|)"]
      ci_l <- ci[interaction_row, 1]
      ci_u <- ci[interaction_row, 2]
    }
    
    publication_results[[k]] <- data.frame(
      Comparison = pair_name,
      Feature = feature,
      
      N_total = nrow(merged_df),
      N_inside = n_inside,
      N_outside = n_outside,
      
      Pearson_R_inside = cor(
        merged_df$score_A[merged_df$inside],
        merged_df$score_B[merged_df$inside],
        use = "complete.obs"
      ),
      
      Interaction_beta = beta,
      SE = se,
      t = tval,
      P = pval,
      CI_lower = ci_l,
      CI_upper = ci_u,
      
      R2 = sm$r.squared,
      Adj_R2 = sm$adj.r.squared
    )
    
    k <- k + 1
  }
}

## combine everything
publication_table <- do.call(rbind, publication_results)

## FDR correction (ignore NA safely)
publication_table$FDR <- p.adjust(publication_table$P, method = "BH")

## sort
publication_table <- publication_table[order(
  publication_table$Comparison,
  publication_table$Feature
), ]

publication_table

feature_order <- c(
  "CpG Islands",
  "non-TE repeats",
  "TE",
  "TSS",
  "Promoters",
  "Gene Bodies",
  "Exons",
  "Introns",
  "Other"
)

comparison_order <- c(
    "PacBio (tail) vs WGBS (tail)",
    "WGBS (tail) vs RRBS (tail)",
    "PacBio (tail) vs RRBS (tail)",  
    "WGBS (blood) vs RRBS (blood)",
    "PacBio (tail) vs WGBS (blood)",
    "WGBS (blood) vs WGBS (tail)",
    "RRBS (blood) vs RRBS (tail)"
)

publication_table <- publication_table %>%
  mutate(
    Comparison = factor(Comparison, levels = comparison_order),
    Feature = factor(Feature, levels = feature_order)
  ) %>%
  arrange(Comparison, Feature)

publication_table
publication_table <- publication_table %>%
  mutate(FDR_sig = case_when(
    FDR < 0.001 ~ "***",
    FDR < 0.01  ~ "**",
    FDR < 0.05  ~ "*",
    TRUE        ~ "N.S."
  ))

format_table <- publication_table %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  mutate(
    P = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)),
    FDR = ifelse(FDR < 0.001, "<0.001", sprintf("%.3f", FDR))
  )
format_table

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/Methods_note/figures")

write.csv(format_table, file="interaction_terms from linear models.csv")

######slope based heatmap#####
############################################
#### Linear model slope-based heatmap #####
############################################

library(dplyr)
library(pheatmap)

#-------------------------
# helper (same as yours)
#-------------------------
p_to_symbol <- function(p){
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ "N.S."
  )
}

#-------------------------
# feature definitions
#-------------------------
feature_list <- list(
  "CpG Islands"   = cpg_islands.gr,
  "non-TE repeats"= repeat.gr,
  "TE"            = TE.gr,
  "TSS"           = gff.genes.TSS.gr,
  "Promoters"     = gff.genes.promoters.gr,
  "Gene Bodies"   = gff.gene.bodies.gr,
  "Exons"         = gff.exons.gr,
  "Introns"       = gff.introns.gr,
  "Other"         = other_regions
)

cols <- c(names(feature_list), "All CpGs")

#-------------------------
# result matrices
#-------------------------
slope_inside  <- matrix(NA, nrow=length(pairs), ncol=length(cols),
                        dimnames=list(names(pairs), cols))

slope_outside <- slope_inside
p_mat <- slope_inside
n_mat <- matrix(0, nrow=length(pairs), ncol=length(cols),
                dimnames=list(names(pairs), cols))

#-------------------------
# main loop
#-------------------------
for(pair_name in names(pairs)){
  
  message("Processing: ", pair_name)
  
  merged_df <- merge_by_coord(
    pairs[[pair_name]]$A[["All CpGs"]],
    pairs[[pair_name]]$B[["All CpGs"]]
  )
  
  gr <- GRanges(
    seqnames = merged_df$seqnames,
    ranges   = IRanges(merged_df$start, merged_df$end)
  )
  
  #-------------------------
  # ALL CpGs (global slope)
  #-------------------------
  fit_all <- lm(score_A ~ score_B, data = merged_df)
  slope_outside[pair_name, "All CpGs"] <- coef(fit_all)["score_B"]
  slope_inside[pair_name, "All CpGs"]  <- coef(fit_all)["score_B"]
  
  n_mat[pair_name, "All CpGs"] <- nrow(merged_df)
  
  #-------------------------
  # per genomic feature
  #-------------------------
  for(feature in names(feature_list)){
    
    merged_df$inside <- overlapsAny(gr, feature_list[[feature]])
    
    n_mat[pair_name, feature] <- sum(merged_df$inside)
    
    # need both groups
    if(length(unique(merged_df$inside)) < 2){
      next
    }
    
    # model with interaction
    fit <- lm(score_A ~ score_B * inside, data = merged_df)
    sm <- summary(fit)
    
    b0 <- coef(fit)["score_B"]
    b_int <- coef(fit)["score_B:insideTRUE"]
    
    # slopes
    slope_outside[pair_name, feature] <- b0
    slope_inside[pair_name, feature]  <- b0 + b_int
    
    # p-value for interaction
    interaction_row <- grep("score_B:insideTRUE",
                            rownames(sm$coefficients))
    
    if(length(interaction_row) == 1){
      p_mat[pair_name, feature] <-
        sm$coefficients[interaction_row, "Pr(>|t|)"]
    }
  }
}

#-------------------------
# OPTIONAL: interaction delta (very useful)
#-------------------------
delta_slope <- slope_inside - slope_outside

#-------------------------
# labels
#-------------------------
label_mat <- matrix("",
                    nrow=nrow(delta_slope),
                    ncol=ncol(delta_slope),
                    dimnames=dimnames(delta_slope))

for(i in 1:nrow(delta_slope)){
  for(j in 1:ncol(delta_slope)){
    
    val <- delta_slope[i,j]
    p   <- p_mat[i,j]
    n   <- n_mat[i,j]
    
    label_mat[i,j] <- sprintf("%.2f %s\n(%s)",
                              val,
                              p_to_symbol(p),
                              n)
  }
}

#-------------------------
# HEATMAP (interaction effect size)
#-------------------------
pheatmap(
  delta_slope,
  display_numbers = label_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Interaction effect (Δ slope): Comparisons across genomic features",
  color = colorRampPalette(c("#4575B4","white","#D73027"))(50),
  breaks = seq(-0.4, 0.4, length.out = 51),
  fontsize = 14,
  fontsize_number = 12
)


###########inter-individual variation#######

# Choose the dataset you want to analyze
datasets <- list(
  "WGBS (tail)" = WGBS_tail_subsets,
  "RRBS (tail)" = RRBS_tail_subsets,
  "WGBS (blood)" = WGBS_blood_subsets,
  "RRBS (blood)" = RRBS_blood_subsets
)

# Initialize a results list
inter_indiv_R <- list()

# Function to compute average pairwise R for each genomic context
compute_inter_individual_R <- function(subset_list) {
  res <- setNames(numeric(length(subset_list)), names(subset_list))
  
  for (context in names(subset_list)) {
    gr <- subset_list[[context]]
    df <- as.data.frame(mcols(gr))
    
    # Select only score columns
    score_cols <- grep("^score_", names(df), value = TRUE)
    if (length(score_cols) < 2) {
      res[context] <- NA
      next
    }
    
    # Compute pairwise correlations
    cor_mat <- cor(df[, score_cols], use = "pairwise.complete.obs", method = "pearson")
    
    # Average off-diagonal R values
    upper_tri <- cor_mat[upper.tri(cor_mat)]
    res[context] <- mean(upper_tri, na.rm = TRUE)
  }
  
  return(res)
}

# Apply function to all datasets
for (set_name in names(datasets)) {
  inter_indiv_R[[set_name]] <- compute_inter_individual_R(datasets[[set_name]])
}

# Combine into a matrix
res_inter_mat <- do.call(rbind, inter_indiv_R)

# ---------- Plot average inter-individual correlation ----------
pheatmap(res_inter_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Average inter-individual correlation (R) per genomic context",
         color = colorRampPalette(c("white","#FEE5D9","#FB6A4A" ))(50),
         breaks = seq(0.5, 1, length.out = 51),
         display_numbers = TRUE,
         number_format = "%.2f",
         fontsize_number = 15,
         fontsize = 15)

######### mean absolute deviation and variance ######
compute_inter_individual_variance <- function(subset_list) {
  
  res_VAR <- setNames(numeric(length(subset_list)), names(subset_list))
  res_MAD <- setNames(numeric(length(subset_list)), names(subset_list))
  res_N   <- setNames(integer(length(subset_list)), names(subset_list))
  
  for (context in names(subset_list)) {
    
    gr <- subset_list[[context]]
    df <- as.data.frame(mcols(gr))
    
    score_cols <- grep("^score_", names(df), value = TRUE)
    
    if (length(score_cols) < 2) {
      res_VAR[context] <- NA
      res_MAD[context] <- NA
      res_N[context]   <- 0
      next
    }
    
    mat <- as.matrix(df[, score_cols])
    
    # remove rows with all NA
    mat <- mat[apply(mat, 1, function(x) any(is.finite(x))), , drop = FALSE]
    
    if (nrow(mat) < 3) {
      res_VAR[context] <- NA
      res_MAD[context] <- NA
      res_N[context]   <- nrow(mat)
      next
    }
    
    # INTER-INDIVIDUAL VARIANCE (main metric)
    per_row_var <- apply(mat, 1, var, na.rm = TRUE)
    res_VAR[context] <- mean(per_row_var, na.rm = TRUE)
    
    # ROBUST VERSION
    per_row_mad <- apply(mat, 1, mad, na.rm = TRUE)
    res_MAD[context] <- mean(per_row_mad, na.rm = TRUE)
    
    res_N[context] <- nrow(mat)
  }
  
  list(VAR = res_VAR, MAD = res_MAD, N = res_N)
}

datasets <- list(
  "WGBS (tail)" = WGBS_tail_subsets,
  "RRBS (tail)" = RRBS_tail_subsets,
  "WGBS (blood)" = WGBS_blood_subsets,
  "RRBS (blood)" = RRBS_blood_subsets
)

inter_indiv_VAR <- list()
inter_indiv_MAD <- list()
inter_indiv_N   <- list()

for (set_name in names(datasets)) {
  res <- compute_inter_individual_variance(datasets[[set_name]])
  inter_indiv_VAR[[set_name]] <- res$VAR
  inter_indiv_MAD[[set_name]] <- res$MAD
  inter_indiv_N[[set_name]]   <- res$N
}

var_mat <- do.call(rbind, inter_indiv_VAR)
mad_mat <- do.call(rbind, inter_indiv_MAD)
n_mat   <- do.call(rbind, inter_indiv_N)

label_mat <- matrix("", nrow = nrow(var_mat), ncol = ncol(var_mat),
                    dimnames = dimnames(var_mat))

for (i in seq_len(nrow(var_mat))) {
  for (j in seq_len(ncol(var_mat))) {
    
    v <- var_mat[i, j]
    n <- n_mat[i, j]
    
    if (is.na(v)) {
      label_mat[i, j] <- "NA"
    } else {
      label_mat[i, j] <- sprintf("%.3f\nn=%d", v, n)
    }
  }
}

pheatmap(mad_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Mean inter-individual median absolute deviation (per feature)",
         color = colorRampPalette(c("white","#C7E9B4","#238B45"))(50),
         fontsize_number = 14,
         fontsize = 14,
         display_numbers = TRUE)

pheatmap(var_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Mean inter-individual variance (per feature)",
         color = colorRampPalette(c("white","#C7E9B4","#238B45"))(50),
         fontsize_number = 14,
         fontsize = 14,
         display_numbers = TRUE,
         legend = TRUE)



# Choose the dataset you want to analyze
datasets <- list(
  "WGBS (tail)" = WGBS_tail_subsets,
  "RRBS (tail)" = RRBS_tail_subsets,
  "WGBS (blood)" = WGBS_blood_subsets,
  "RRBS (blood)" = RRBS_blood_subsets
)

# Initialize results containers
inter_indiv_R <- list()
inter_indiv_N <- list()

# Compute average pairwise R and CpG counts per genomic context
compute_inter_individual_R <- function(subset_list) {
  res_R <- setNames(numeric(length(subset_list)), names(subset_list))
  res_N <- setNames(integer(length(subset_list)), names(subset_list))
  
  for (context in names(subset_list)) {
    gr <- subset_list[[context]]
    df <- as.data.frame(mcols(gr))
    score_cols <- grep("^score_", names(df), value = TRUE)
    
    if (length(score_cols) < 2) {
      res_R[context] <- NA
      res_N[context] <- 0
      next
    }
    
    cor_mat <- cor(df[, score_cols], use = "pairwise.complete.obs", method = "pearson")
    upper_tri <- cor_mat[upper.tri(cor_mat)]
    
    res_R[context] <- mean(upper_tri, na.rm = TRUE)
    res_N[context] <- sum(complete.cases(df[, score_cols]))  # number of CpGs used
  }
  
  return(list(R = res_R, N = res_N))
}

# Apply to all datasets
for (set_name in names(datasets)) {
  res <- compute_inter_individual_R(datasets[[set_name]])
  inter_indiv_R[[set_name]] <- res$R
  inter_indiv_N[[set_name]] <- res$N
}

# Combine into matrices
res_inter_mat <- do.call(rbind, inter_indiv_R)
n_inter_mat <- do.call(rbind, inter_indiv_N)

# Combine R and N into labels: R on top, n below
label_mat <- matrix("", nrow = nrow(res_inter_mat), ncol = ncol(res_inter_mat),
                    dimnames = dimnames(res_inter_mat))
for (i in seq_len(nrow(res_inter_mat))) {
  for (j in seq_len(ncol(res_inter_mat))) {
    r <- res_inter_mat[i, j]
    n <- n_inter_mat[i, j]
    if (is.na(r)) {
      label_mat[i, j] <- sprintf("NA\n(%s)", n)
    } else {
      label_mat[i, j] <- sprintf("%.2f\n(%s)", r, n)
    }
  }
}

# Plot heatmap
pheatmap(res_inter_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Average inter-individual correlation (R) per genomic context",
         color = colorRampPalette(c("white","#FEE5D9","#FB6A4A" ))(50),
         breaks = seq(0.5, 1, length.out = 51),
         display_numbers = label_mat,
         fontsize_number = 15,
         fontsize = 15)

######## with P-values######
library(GenomicRanges)
library(GenomicFeatures)
library(dplyr)
library(tidyr)
library(pheatmap)

# ---------------------------
# helper: merge by coordinates
# ---------------------------
merge_by_coord <- function(grA, grB, score_name_A = "score", score_name_B = "score") {
  dfA <- as.data.frame(mcols(grA))
  dfA$seqnames <- as.character(seqnames(grA))
  dfA$start <- start(grA)
  dfA$end <- end(grA)
  dfA <- dfA[, c("seqnames", "start", "end", score_name_A)]
  names(dfA)[4] <- "score_A"
  
  dfB <- as.data.frame(mcols(grB))
  dfB$seqnames <- as.character(seqnames(grB))
  dfB$start <- start(grB)
  dfB$end <- end(grB)
  dfB <- dfB[, c("seqnames", "start", "end", score_name_B)]
  names(dfB)[4] <- "score_B"
  
  inner_join(dfA, dfB, by = c("seqnames", "start", "end"))
}

# ---------------------------
# helper: correlation test
# ---------------------------
safe_cor_test <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3) return(list(r = NA, p = NA))
  if (var(x) == 0 || var(y) == 0) return(list(r = NA, p = NA))
  
  ct <- cor.test(x, y, method = "pearson")
  list(r = unname(ct$estimate), p = ct$p.value)
}

# ---------------------------
# p-value → stars
# ---------------------------
p_to_symbol <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "N.S."
  )
}

# ---------------------------
# REGION LIST
# ---------------------------
all_regions <- reduce(c(
  cpg_islands.gr,
  TE.gr,
  repeat.gr,
  gff.genes.TSS.gr,
  gff.genes.promoters.gr,
  gff.gene.bodies.gr,
  gff.exons.gr,
  gff.introns.gr
))
strand(all_regions) <- "*"

# ---------------------------
# DATASETS (same as yours)
# ---------------------------
datasets <- list(
  "WGBS (tail)" = WGBS_tail_subsets,
  "RRBS (tail)" = RRBS_tail_subsets,
  "WGBS (blood)" = WGBS_blood_subsets,
  "RRBS (blood)" = RRBS_blood_subsets
)

# ---------------------------
# INTER-INDIVIDUAL FUNCTION (FIXED)
# ---------------------------
compute_inter_individual <- function(subset_list) {
  
  res_R <- setNames(numeric(length(subset_list)), names(subset_list))
  res_P <- setNames(numeric(length(subset_list)), names(subset_list))
  res_N <- setNames(integer(length(subset_list)), names(subset_list))
  
  for (context in names(subset_list)) {
    
    gr <- subset_list[[context]]
    df <- as.data.frame(mcols(gr))
    score_cols <- grep("^score_", names(df), value = TRUE)
    
    if (length(score_cols) < 2) {
      res_R[context] <- NA
      res_P[context] <- NA
      res_N[context] <- 0
      next
    }
    
    # correlation matrix
    cor_mat <- cor(df[, score_cols], use = "pairwise.complete.obs")
    
    # p-value matrix
    p_mat <- matrix(NA, ncol = length(score_cols), nrow = length(score_cols))
    colnames(p_mat) <- colnames(cor_mat)
    rownames(p_mat) <- rownames(cor_mat)
    
    for (i in 1:(length(score_cols)-1)) {
      for (j in (i+1):length(score_cols)) {
        ct <- cor.test(df[[score_cols[i]]],
                       df[[score_cols[j]]],
                       method = "pearson")
        p_mat[i, j] <- ct$p.value
        p_mat[j, i] <- ct$p.value
      }
    }
    
    upper_r <- cor_mat[upper.tri(cor_mat)]
    upper_p <- p_mat[upper.tri(p_mat)]
    
    res_R[context] <- mean(upper_r, na.rm = TRUE)
    res_P[context] <- mean(upper_p, na.rm = TRUE)
    res_N[context] <- sum(complete.cases(df[, score_cols]))
  }
  
  list(R = res_R, P = res_P, N = res_N)
}

# ---------------------------
# RUN ANALYSIS
# ---------------------------
inter_indiv_R <- list()
inter_indiv_P <- list()
inter_indiv_N <- list()

for (set_name in names(datasets)) {
  res <- compute_inter_individual(datasets[[set_name]])
  inter_indiv_R[[set_name]] <- res$R
  inter_indiv_P[[set_name]] <- res$P
  inter_indiv_N[[set_name]] <- res$N
}

res_inter_mat <- do.call(rbind, inter_indiv_R)
res_inter_pmat <- do.call(rbind, inter_indiv_P)
n_inter_mat <- do.call(rbind, inter_indiv_N)

# ---------------------------
# LABEL MATRIX (R + SIGNIFICANCE + N)
# ---------------------------
label_mat <- matrix("", nrow = nrow(res_inter_mat), ncol = ncol(res_inter_mat),
                    dimnames = dimnames(res_inter_mat))

for (i in seq_len(nrow(res_inter_mat))) {
  for (j in seq_len(ncol(res_inter_mat))) {
    
    r <- res_inter_mat[i, j]
    p <- res_inter_pmat[i, j]
    n <- n_inter_mat[i, j]
    
    sig <- p_to_symbol(p)
    
    if (is.na(r)) {
      label_mat[i, j] <- sprintf("NA\n(%s)", n)
    } else {
      label_mat[i, j] <- sprintf("%.2f %s\n(%s)", r, sig, n)
    }
  }
}

# ---------------------------
# HEATMAP
# ---------------------------
pheatmap(res_inter_mat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Average inter-individual correlation (R) + significance",
         color = colorRampPalette(c("white","#FEE5D9","#FB6A4A"))(50),
         breaks = seq(0.5, 1, length.out = 51),
         display_numbers = label_mat,
         fontsize_number = 14,
         fontsize = 14)



############################################################
# Correlation heatmap with embedded CpG density heatmaps
############################################################

library(ggplot2)
library(dplyr)
library(patchwork)
library(grid)
library(scales)

############################################################
# helper functions
############################################################

merge_by_coord <- function(grA, grB,
                           score_name_A = "score",
                           score_name_B = "score") {
  
  dfA <- data.frame(
    seqnames = as.character(seqnames(grA)),
    start    = start(grA),
    end      = end(grA),
    score_A  = mcols(grA)[[score_name_A]]
  )
  
  dfB <- data.frame(
    seqnames = as.character(seqnames(grB)),
    start    = start(grB),
    end      = end(grB),
    score_B  = mcols(grB)[[score_name_B]]
  )
  
  inner_join(dfA, dfB,
             by = c("seqnames","start","end"))
}

calc_r <- function(df) {
  
  if(nrow(df) < 3)
    return(NA)
  
  x <- df$score_A
  y <- df$score_B
  
  keep <- is.finite(x) & is.finite(y)
  
  x <- x[keep]
  y <- y[keep]
  
  if(length(x) < 3)
    return(NA)
  
  if(var(x) == 0 || var(y) == 0)
    return(NA)
  
  cor(x,y)
}

############################################################
# function to create one cell
############################################################

make_cell <- function(merged_df,
                      x_label = "score_A",
                      y_label = "score_B",
                      fill_colour = "grey90") {
  
  if (is.null(merged_df) || nrow(merged_df) < 3) {
    
    p <- ggplot() +
      theme_void() +
      annotate("text",
               x = 0.5,
               y = 0.5,
               label = "NA")
    
    return(p)
  }
  
  R <- calc_r(merged_df)
  N <- nrow(merged_df)
  
  ggplot(merged_df,
         aes(score_A, score_B)) +
    
    geom_bin2d(
      bins = 10,
      aes(fill = after_stat(count / max(count)))
    ) +
    
    scale_fill_gradient2(
      name = "Relative CpG density 
      (% per bin)",
      low = "lightblue3",
      mid = "goldenrod",
      high = "darkred",
      midpoint = 0.5,
      labels = scales::percent
    ) +
    
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      colour = "black",
      linewidth = 0.25,
      se = FALSE
    ) +
    labs(
      x = x_label,
      y = y_label
    )+
    theme_minimal(base_size = 20) +
    
    theme(
      legend.position = "left",
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.4
      ),
      axis.line = element_line(colour = "black"),
      axis.ticks = element_line(colour = "black")
    )
}
############################################################
# build all merged data
############################################################

region_names <- c(
  "All CpGs"
)

############################################################
# create cell plots
############################################################

plot_list <- list()

parse_pair_labels <- function(pair_name) {
  parts <- strsplit(pair_name, " vs ")[[1]]
  
  x_label <- parts[1]
  y_label <- parts[2]
  
  list(x = x_label, y = y_label)
}


for(pair_name in names(pairs)) {
  
  row_plots <- list()
  
  A_subs <- pairs[[pair_name]]$A
  B_subs <- pairs[[pair_name]]$B
  
  for(reg in region_names) {
    
    cat(pair_name, ":", reg, "\n")
    
    merged_df <- tryCatch({
      
      merge_by_coord(
        A_subs[[reg]],
        B_subs[[reg]]
      )
      
    }, error = function(e) NULL)
    
    labels <- parse_pair_labels(pair_name)
    
    row_plots[[reg]] <- make_cell(
      merged_df,
      x_label = labels$x,
      y_label = labels$y
    )
    
  }
  
  plot_list[[pair_name]] <- wrap_plots(
    row_plots,
    nrow = 1
  )
  
}

############################################################
# assemble final figure
############################################################

final_plot <- wrap_plots(
  plot_list,
  ncol = 1
)
final_plot 


#### All comparisons####
############################################################
# function to create one cell
############################################################

make_cell <- function(merged_df,
                      x_label = "score_A",
                      y_label = "score_B",
                      fill_colour = "grey90") {
  
  if (is.null(merged_df) || nrow(merged_df) < 3) {
    
    p <- ggplot() +
      theme_void() +
      annotate("text",
               x = 0.5,
               y = 0.5,
               label = "NA")
    
    return(p)
  }
  
  R <- calc_r(merged_df)
  N <- nrow(merged_df)
  
  ggplot(merged_df,
         aes(score_A, score_B)) +
    
    geom_bin2d(
      bins = 10,
      aes(fill = after_stat(count / max(count)))
    ) +
    
    scale_fill_gradient2(
      name = "Relative CpG density 
      (% per bin)",
      low = "lightblue3",
      mid = "goldenrod",
      high = "darkred",
      midpoint = 0.5,
      labels = scales::percent
    ) +
    
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      colour = "black",
      linewidth = 0.25,
      se = FALSE
    ) +
    labs(
      x = x_label,
      y = y_label
    )+
    theme_minimal(base_size = 20) +
    
    theme(
      legend.position = "none",
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.4
      ),
      axis.line = element_line(colour = "black"),
      axis.ticks = element_line(colour = "black")
    )
}

region_names <- c(
  "CpG Islands",
  "non-TE repeats",
  "TE",
  "TSS",
  "Promoters",
  "Gene Bodies",
  "Exons",
  "Introns",
  "Other",
  "All CpGs"
)

############################################################
# create cell plots
############################################################

plot_list <- list()

parse_pair_labels <- function(pair_name) {
  parts <- strsplit(pair_name, " vs ")[[1]]
  
  x_label <- parts[1]
  y_label <- parts[2]
  
  list(x = x_label, y = y_label)
}


for(pair_name in names(pairs)) {
  
  row_plots <- list()
  
  A_subs <- pairs[[pair_name]]$A
  B_subs <- pairs[[pair_name]]$B
  
  for(reg in region_names) {
    
    cat(pair_name, ":", reg, "\n")
    
    merged_df <- tryCatch({
      
      merge_by_coord(
        A_subs[[reg]],
        B_subs[[reg]]
      )
      
    }, error = function(e) NULL)
    
    labels <- parse_pair_labels(pair_name)
    
    row_plots[[reg]] <- make_cell(
      merged_df,
      x_label = labels$x,
      y_label = labels$y
    )
    
  }
  
  plot_list[[pair_name]] <- wrap_plots(
    row_plots,
    nrow = 1
  )
  
}

############################################################
# assemble final figure
############################################################

final_plot <- wrap_plots(
  plot_list,
  ncol = 1
)
final_plot 

