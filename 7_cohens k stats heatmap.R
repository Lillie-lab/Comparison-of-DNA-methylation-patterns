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
library(pheatmap)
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

###############################################################################
# GENOMIC CONTEXT REGIONS
###############################################################################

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

# infer approximate genome ranges from all datasets
seqs <- seqlevels(pb.gr)
max_ends_per_seq <- sapply(seqs, function(s) {
  ends <- c()
  for (gr in list(pb.gr, cpg_islands.gr, repeat.gr, TE.gr,
                  gff.genes.TSS.gr, gff.genes.promoters.gr,
                  gff.gene.bodies.gr, gff.exons.gr, gff.introns.gr)) {
    sub <- gr[seqnames(gr) == s]
    if (length(sub) > 0) ends <- c(ends, end(sub))
  }
  if (length(ends) == 0) return(1L)
  return(max(ends, na.rm = TRUE))
})

genome_ranges <- GRanges(
  seqnames = seqs,
  ranges   = IRanges(start = 1, end = max_ends_per_seq)
)
strand(genome_ranges) <- "*"

other_regions <- GenomicRanges::setdiff(genome_ranges, all_regions)
strand(other_regions) <- "*"

###############################################################################
# SUBSET BY GENOMIC CONTEXT
###############################################################################

make_subsets <- function(gr) {
  list(
    "CpG Islands"   = subsetByOverlaps(gr, cpg_islands.gr),
    "non-TE repeats" = subsetByOverlaps(gr, repeat.gr),
    "TE"            = subsetByOverlaps(gr, TE.gr),
    "TSS"           = subsetByOverlaps(gr, gff.genes.TSS.gr),
    "Promoters"     = subsetByOverlaps(gr, gff.genes.promoters.gr),
    "Gene Bodies"   = subsetByOverlaps(gr, gff.gene.bodies.gr),
    "Exons"         = subsetByOverlaps(gr, gff.exons.gr),
    "Introns"       = subsetByOverlaps(gr, gff.introns.gr),
    "Other"         = subsetByOverlaps(gr, other_regions),
    "All CpGs"      = gr
  )
}

PB_subsets         <- make_subsets(pb.gr)
WGBS_tail_subsets  <- make_subsets(meth_WGBS_tail.gr)
RRBS_tail_subsets  <- make_subsets(meth_RRBS_tail.gr)
WGBS_blood_subsets <- make_subsets(meth_WGBS_blood.gr)
RRBS_blood_subsets <- make_subsets(meth_RRBS_blood.gr)

pairs <- list(
  "PacBio (tail) vs WGBS (tail)"   = list(A = PB_subsets,         B = WGBS_tail_subsets),
  "WGBS (tail) vs RRBS (tail)"     = list(A = WGBS_tail_subsets,  B = RRBS_tail_subsets),
  "PacBio (tail) vs RRBS (tail)"   = list(A = PB_subsets,         B = RRBS_tail_subsets),
  "WGBS (blood) vs RRBS (blood)"   = list(A = WGBS_blood_subsets, B = RRBS_blood_subsets),
  "PacBio (tail) vs WGBS (blood)"  = list(A = PB_subsets,         B = WGBS_blood_subsets),
  "WGBS (blood) vs WGBS (tail)"    = list(A = WGBS_blood_subsets, B = WGBS_tail_subsets),
  "RRBS (blood) vs RRBS (tail)"    = list(A = RRBS_blood_subsets, B = RRBS_tail_subsets)
)

cols <- c("CpG Islands", "non-TE repeats", "TE", "TSS", "Promoters",
          "Gene Bodies", "Exons", "Introns", "Other", "All CpGs")

###############################################################################
# HELPER FUNCTIONS
###############################################################################

# merge two GRanges by exact coordinates, returning score_A and score_B columns
merge_by_coord <- function(grA, grB,
                           score_name_A = "score",
                           score_name_B = "score") {
  dfA <- as.data.frame(mcols(grA))
  dfA$seqnames <- as.character(seqnames(grA))
  dfA$start    <- start(grA)
  dfA$end      <- end(grA)
  if (!score_name_A %in% colnames(dfA))
    stop("score column ", score_name_A, " not found in grA")
  dfA <- dfA[, c("seqnames", "start", "end", score_name_A), drop = FALSE]
  names(dfA)[4] <- "score_A"
  
  dfB <- as.data.frame(mcols(grB))
  dfB$seqnames <- as.character(seqnames(grB))
  dfB$start    <- start(grB)
  dfB$end      <- end(grB)
  if (!score_name_B %in% colnames(dfB))
    stop("score column ", score_name_B, " not found in grB")
  dfB <- dfB[, c("seqnames", "start", "end", score_name_B), drop = FALSE]
  names(dfB)[4] <- "score_B"
  
  inner_join(dfA, dfB, by = c("seqnames", "start", "end"))
}

# bin % methylation into 5 ordered categories
# [0,20) = 1, [20,40) = 2, [40,60) = 3, [60,80) = 4, [80,100] = 5
bin_methylation <- function(x) {
  cut(x,
      breaks = c(-Inf, 20, 40, 60, 80, Inf),
      labels = 1:5,
      right  = FALSE)
}

# weighted Cohen's kappa with quadratic weights + large-sample p-value
calc_weighted_kappa <- function(bx, by, n_cats = 5) {
  
  # quadratic weight matrix: w[i,j] = 1 - ((i-j)/(n_cats-1))^2
  W <- matrix(0, n_cats, n_cats)
  for (i in 1:n_cats)
    for (j in 1:n_cats)
      W[i, j] <- 1 - ((i - j) / (n_cats - 1))^2
  
  tab <- table(factor(bx, levels = 1:n_cats),
               factor(by, levels = 1:n_cats))
  n <- sum(tab)
  if (n == 0) return(list(kappa = NA, p = NA, n = 0L))
  
  P     <- tab / n                   # observed proportions
  row_m <- rowSums(P)
  col_m <- colSums(P)
  E     <- outer(row_m, col_m)       # expected under independence
  
  po <- sum(W * P)
  pe <- sum(W * E)
  
  if (pe == 1) return(list(kappa = NA, p = NA, n = as.integer(n)))
  
  kappa <- (po - pe) / (1 - pe)
  
  # large-sample SE (Fleiss & Cohen 1973)
  w_row <- as.vector(W %*% col_m)
  w_col <- as.vector(t(W) %*% row_m)
  
  A <- 0
  for (i in 1:n_cats)
    for (j in 1:n_cats)
      A <- A + P[i, j] * (W[i, j] - (w_row[i] + w_col[j]) * (1 - kappa))^2
  
  var_kappa <- (A - (kappa - pe * (1 - kappa))^2) / (n * (1 - pe)^2)
  
  if (is.na(var_kappa) || var_kappa <= 0)
    return(list(kappa = kappa, p = NA, n = as.integer(n)))
  
  se <- sqrt(var_kappa)
  z  <- kappa / se
  p  <- 2 * pnorm(-abs(z))
  
  list(kappa = kappa, p = p, n = as.integer(n))
}

# wrapper: takes merged data.frame, bins scores, returns kappa + p + n
safe_kappa_test_df <- function(df,
                               colx = "score_A",
                               coly = "score_B") {
  
  if (is.null(df) || nrow(df) < 3)
    return(list(kappa = NA, p = NA, n = 0L))
  
  x  <- df[[colx]]
  y  <- df[[coly]]
  ok <- is.finite(x) & is.finite(y)
  x  <- x[ok];  y <- y[ok]
  
  if (length(x) < 3)
    return(list(kappa = NA, p = NA, n = length(x)))
  
  bx  <- bin_methylation(x)
  by  <- bin_methylation(y)
  ok2 <- !is.na(bx) & !is.na(by)
  bx  <- as.integer(bx[ok2])
  by  <- as.integer(by[ok2])
  
  if (length(bx) < 3)
    return(list(kappa = NA, p = NA, n = length(bx)))
  
  calc_weighted_kappa(bx, by, n_cats = 5)
}

# significance stars
p_to_symbol <- function(p) {
  dplyr::case_when(
    is.na(p)   ~ "",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ "N.S."
  )
}

###############################################################################
# RESULT MATRICES
###############################################################################

res_mat <- matrix(NA_real_,    nrow = length(pairs), ncol = length(cols),
                  dimnames = list(names(pairs), cols))
p_mat   <- matrix(NA_real_,    nrow = length(pairs), ncol = length(cols),
                  dimnames = list(names(pairs), cols))
n_mat   <- matrix(NA_integer_, nrow = length(pairs), ncol = length(cols),
                  dimnames = list(names(pairs), cols))

###############################################################################
# MAIN LOOP
###############################################################################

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
      p_mat[pair_name, reg]   <- NA
      n_mat[pair_name, reg]   <- 0L
      next
    }
    
    kt <- safe_kappa_test_df(merged_df)
    
    res_mat[pair_name, reg] <- kt$kappa
    p_mat[pair_name, reg]   <- kt$p
    n_mat[pair_name, reg]   <- kt$n
    
    message(sprintf("[%s] %s: n=%s, kappa=%s, p=%s",
                    pair_name, reg,
                    kt$n,
                    round(kt$kappa, 3),
                    signif(kt$p,    3)))
  }
}

###############################################################################
# LABEL MATRIX (kappa + significance stars + n)
###############################################################################

label_mat <- matrix("", nrow = nrow(res_mat), ncol = ncol(res_mat),
                    dimnames = dimnames(res_mat))

for (i in seq_len(nrow(res_mat))) {
  for (j in seq_len(ncol(res_mat))) {
    k   <- res_mat[i, j]
    p   <- p_mat[i, j]
    n   <- n_mat[i, j]
    sig <- p_to_symbol(p)
    if (is.na(k)) {
      label_mat[i, j] <- sprintf("NA\n(%s)", n)
    } else {
      label_mat[i, j] <- sprintf("%.2f %s\n(%s)", k, sig, n)
    }
  }
}

###############################################################################
# HEATMAP
###############################################################################

pheatmap(
  res_mat,
  display_numbers = label_mat,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  main   = "Technology comparison: Weighted Cohen's κ (quadratic, 5 ordinal bins) across genomic contexts",
  color  = colorRampPalette(c("white", "#FEE5D9", "#FB6A4A"))(100),
  breaks = seq(0.5, 1, length.out = 101),
  fontsize_number = 14,
  fontsize        = 14,
  legend          = TRUE
)

