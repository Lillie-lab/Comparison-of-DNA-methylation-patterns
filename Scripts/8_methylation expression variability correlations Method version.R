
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

##low read counts removed as outlier###
RNA_data<- RNA_data[, !colnames(RNA_data) %in% "F45"]
##low effective read count removed as outlier###
RNA_data<- RNA_data[, !colnames(RNA_data) %in% "M41"]

count_cols <- grep("^[FM]", colnames(RNA_data))

RNA_data$SD <- apply(RNA_data[, count_cols], 1, sd)

RNA_data$MAD <- apply(RNA_data[, count_cols], 1, mad)

RNA_data$CV <-
  RNA_data$SD / RNA_data$score

RNA_data$logCV <-
  log2(RNA_data$SD / RNA_data$score + 1)

RNA_data

# Library size per sample
lib_sizes <- colSums(RNA_data[, 1:76])  # exclude score columns
barplot(sort(lib_sizes), las=2, cex.names=0.5, 
        main="Library Size per Sample",
        ylab="Total Counts")
abline(h=mean(lib_sizes), col="red", lty=2)
abline(h=mean(lib_sizes) - 2*sd(lib_sizes), col="orange", lty=2)

# Flag outliers
outliers <- names(lib_sizes[lib_sizes < mean(lib_sizes) - 2*sd(lib_sizes)])
print(outliers)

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
gff.genes.2bp.gr<-promoters(gff.genes.gr,upstream = 2,downstream = 0)
gff.genes.2bp.gr
gene_anno <- as.data.frame(mcols(gff.genes.2bp.gr))
head(gene_anno)

# Create a data frame with expression scores
RNA_df <- data.frame(
  gene_name = rownames(RNA_data),
  z_score   = RNA_data$z_score,
  log_score = RNA_data$log_score,
  score =RNA_data$score,
  score_perecntage = RNA_data$score_perecntage,
  SD = RNA_data$SD,
  MAD = RNA_data$MAD,
  CV = RNA_data$CV,
  logCV = RNA_data$logCV
)

#  Match expression data to gene annotation by gene_name
common_genes <- intersect(gene_anno$gene_name, RNA_df$gene_name)

# Subset GFF to only those genes with expression data
expr_anno <- gff.genes.2bp.gr[gff.genes.2bp.gr$gene_name %in% common_genes]

#  Add the z_score (or log_score) as a metadata column called 'score'
expr_anno$score <- RNA_df$log_score[match(expr_anno$gene_name, RNA_df$gene_name)]
expr_anno$SD <- RNA_df$SD[match(expr_anno$gene_name, RNA_df$gene_name)]
expr_anno$MAD <- RNA_df$MAD[match(expr_anno$gene_name, RNA_df$gene_name)]
expr_anno$CV <- RNA_df$CV[match(expr_anno$gene_name, RNA_df$gene_name)]
expr_anno$logCV <- RNA_df$logCV[match(expr_anno$gene_name, RNA_df$gene_name)]

#  This is your expression GRanges object
RNA_expression_gr <- expr_anno

RNA_expression_gr

#overall correlation methylation against gene expression per positions#####
library(patchwork)

# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$score,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$score
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot


######meth vs CV correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$CV,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$CV
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_CV <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        base.size = 20)

final_plot_CV

library(gridExtra)
library(grid)

g1 <- patchwork::patchworkGrob(final_plot)
g2 <- patchwork::patchworkGrob(final_plot_CV)

combined_plot <- grid.arrange(
  g1,
  g2,
  ncol = 1,
  top = NULL
)
combined_plot


######meth vs SD correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$SD,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$SD
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_SD <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot_SD

######meth vs MAD correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$MAD,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$MAD
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_MAD <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot_MAD



######meth vs logCV correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$logCV,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$logCV
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_logCV <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot_logCV


cor(RNA_expression_gr$score, RNA_expression_gr$SD,
    method = "spearman")

cor(RNA_expression_gr$score, RNA_expression_gr$MAD,
    method = "spearman")

cor(RNA_expression_gr$SD, RNA_expression_gr$MAD,
    method = "spearman")

sum(is.na(RNA_expression_gr$CV))
sum(is.na(RNA_expression_gr$logCV))

cor(RNA_expression_gr$score,
    RNA_expression_gr$CV,
    method="spearman",
    use="complete.obs")

cor(RNA_expression_gr$score,
    RNA_expression_gr$logCV,
    method="spearman",
    use="complete.obs")


library(DESeq2)

# select only individual count columns
count_cols <- grep("^[FM]", colnames(RNA_data))

count_matrix <- as.matrix(RNA_data[, count_cols])

# ensure integer counts
count_matrix <- round(count_matrix)

# make sure genes are rownames
rownames(count_matrix) <- rownames(RNA_data)

sample_info <- data.frame(
  row.names = colnames(count_matrix),
  sex = ifelse(grepl("^F", colnames(count_matrix)), "F", "M")
)


dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~1
)

vsd <- vst(dds, blind = TRUE)

expr_vst <- assay(vsd)

SD_vst <- apply(expr_vst, 1, sd)
MAD_vst <- apply(expr_vst, 1, mad)

RNA_expression_gr$SD_vst <- SD_vst[match(
  RNA_expression_gr$gene_name,
  rownames(expr_vst)
)]

RNA_expression_gr$MAD_vst <- MAD_vst[match(
  RNA_expression_gr$gene_name,
  rownames(expr_vst)
)]

RNA_expression_gr

######meth vs SD_vst correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$SD_vst,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$SD_vst
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_SD_vst <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot_SD_vst

######meth vs MAD_vst correlation#####
# ----------------------------
# TSS definition
# ----------------------------
tss <- resize(RNA_expression_gr, width = 1, fix = "start")
tss_5kb <- promoters(tss, upstream = 5000, downstream = 5000)

# ----------------------------
# CpGi annotation
# ----------------------------
is_cpgi <- countOverlaps(gff.genes.5000.TSS.5000.gr, cpg_islands.gr) > 0

TSS_cpgi    <- gff.genes.5000.TSS.5000.gr[is_cpgi]
TSS_no_cpgi <- gff.genes.5000.TSS.5000.gr[!is_cpgi]

# ----------------------------
# correlation per group
# ----------------------------
get_corr <- function(meth_gr, label) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  if (length(hits) == 0) return(NULL)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$MAD_vst,
    subset = label
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin, subset) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# overall correlation (black line + legend entry)
# ----------------------------
get_overall <- function(meth_gr) {
  
  hits <- findOverlaps(meth_gr, tss_5kb)
  
  cpg_hits  <- meth_gr[queryHits(hits)]
  gene_hits <- RNA_expression_gr[subjectHits(hits)]
  
  rel_pos <- start(cpg_hits) - start(tss[subjectHits(hits)])
  strand_sign <- ifelse(as.character(strand(gene_hits)) == "-", -1, 1)
  rel_pos <- rel_pos * strand_sign
  
  df <- data.frame(
    rel_pos = rel_pos,
    meth = cpg_hits$score,
    expr = gene_hits$MAD_vst
  )
  
  df$bin <- cut(df$rel_pos,
                breaks = seq(-5000, 5000, 50),
                include.lowest = TRUE)
  
  df %>%
    group_by(bin) %>%
    summarise(
      midpoint = mean(as.numeric(sub("\\((.+),.*", "\\1", as.character(bin)))) + 25,
      r = cor(meth, expr,
              method = "spearman",
              use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}

# ----------------------------
# datasets
# ----------------------------
datasets <- list(
  "PacBio"     = pb.gr,
  "WGBS tail"  = meth_WGBS_tail,
  "WGBS blood" = meth_WGBS_blood,
  "RRBS tail"  = meth_RRBS_tail,
  "RRBS blood" = meth_RRBS_blood
)

plots <- list()

# ----------------------------
# main loop
# ----------------------------
for (nm in names(datasets)) {
  
  meth <- datasets[[nm]]
  
  cpgi    <- subsetByOverlaps(meth, TSS_cpgi)
  no_cpgi <- subsetByOverlaps(meth, TSS_no_cpgi)
  
  corr <- bind_rows(
    get_corr(cpgi, "With CpGi"),
    get_corr(no_cpgi, "Without CpGi")
  )
  
  overall <- get_overall(meth)
  
  p <- ggplot(corr, aes(midpoint, r, color = subset)) +
    
    # CpGi vs non-CpGi curves
    geom_smooth(se = TRUE, method = "loess", span = 0.3, linewidth = 1) +
    
    # overall dataset (BLACK + legend entry)
    geom_smooth(
      data = overall,
      aes(midpoint, r, color = "All genes"),
      inherit.aes = FALSE,
      se = FALSE,
      linewidth = 1.2
    ) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    
    scale_color_manual(
      values = c(
        "With CpGi" = "#56B4E9",
        "Without CpGi" = "#D55E00",
        "All genes" = "black"
      )
    ) +
    
    labs(
      title = nm,
      x = "Position relative to TSS (bp)",
      y = "Spearman correlation (ρ)",
      color = "Group"
    ) +
    
    coord_cartesian(ylim = c(-1, 1)) +
    
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "bottom"
    )
  
  plots[[nm]] <- p
}

# ----------------------------
# shared legend + final layout
# ----------------------------
final_plot_MAD_vst <- wrap_plots(plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

final_plot_MAD_vst

