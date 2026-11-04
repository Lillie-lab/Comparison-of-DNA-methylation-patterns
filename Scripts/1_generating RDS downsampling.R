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

###Pacbio#####
# Define the path (change if your filename is different)
bed_path <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/pacbio/m84045_250221_170159_s4.hifi_reads.bc2159.pbmm2.combined.bed.gz"

# Read the gzipped BED file, skipping comment lines
dt <- fread(
  bed_path,
  skip = "#",  # skips lines starting with #
  col.names = c("chrom", "start", "end", "mod_score", "type", "coverage", "est_mod_count", "est_unmod_count", "discretized_mod_score")
)

# Convert to GRanges (note BED is 0-based, GRanges is 1-based)
pb.gr <- GRanges(
  seqnames = dt$chrom,
  ranges = IRanges(start = dt$start + 1, end = dt$end),
  strand = "*",
  mod_score = dt$mod_score,
  type = dt$type,
  coverage = dt$coverage,
  est_mod_count = dt$est_mod_count,
  est_unmod_count = dt$est_unmod_count,
  discretized_mod_score = dt$discretized_mod_score
)

# Preview
pb.gr
# Rename metadata column
colnames(mcols(pb.gr))[colnames(mcols(pb.gr)) == "discretized_mod_score"] <- "score"
colnames(mcols(pb.gr))[colnames(mcols(pb.gr)) == "est_mod_count"] <- "methylated_cpg"
colnames(mcols(pb.gr))[colnames(mcols(pb.gr)) == "est_unmod_count"] <- "unmethylated_cpg"

pb.gr<-pb.gr[pb.gr$coverage >= 5]

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(pb.gr, file = "pb.gr.rds")


####WGBS#####

file.paths.1 <- list.files(path = "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/WGBS cov.gz", 
                         pattern = "*.cov.gz$", full.names = TRUE)
file.list.1 <- as.list(file.paths.1)

tempdata<- fread("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/temp_incubation_exp_2025.csv")
tempdata$Sample_Name <- gsub("_", "-", tempdata$Sample_Name)

file.vector <- unlist(file.list.1)

# Step 2: Extract base names
sample.list <- gsub("\\.deduplicated|\\.bismark\\.cov\\.gz", "",basename(file.vector))
sample.list <- gsub("\\_pe$","",sample.list)
# Check the result
sample.list<-unlist(sample.list)
sample.list<-as.list(sample.list)
#filter for samples
data_filtered <- tempdata[tempdata$Sample_Name %in% sample.list, ]
#match the order of the sample.list
data_filtered<-data_filtered[match(sample.list, data_filtered$Sample_Name)]
print(data_filtered)
print(sample.list)
#the step above is important to make sure your variables are in the same order as the order of the smaple.list#

sex.numeric <- as.numeric(factor(data_filtered$SEX, levels = c("M", "F"))) - 1


myobj_WGBS_tail <- methRead(file.list.1,
                       sample.id=sample.list,
                       pipeline = "bismarkCoverage",
                       assembly="rLacAgi1",
                       treatment=sex.numeric,
                       mincov = 5,
                       header=FALSE)


class(myobj_WGBS_tail)

meth_WGBS_tail=unite(myobj_WGBS_tail, destrand=FALSE)
meth_WGBS_tail
#n=15 3,609,883 CpGs

# Subset first 5 samples
keep_idx <- 1:5

file.list.sub <- file.list.1[keep_idx]
sample.list.sub <- sample.list[keep_idx]

data_filtered.sub <- data_filtered[keep_idx, ]

sex.numeric.sub <- as.numeric(
  factor(data_filtered.sub$SEX, levels = c("M", "F"))
) - 1

# Re-run methylation reading
myobj_WGBS_tail_sub <- methRead(
  file.list.sub,
  sample.id = sample.list.sub,
  pipeline = "bismarkCoverage",
  assembly = "rLacAgi1",
  treatment = sex.numeric.sub,
  mincov = 5,
  header = FALSE
)

#FILTERING and NORMALISATION doesn't impact the overall trends too much so I don't think its neccessary but it should be applied to differential methylation analysis

meth_WGBS_tail_sub=methylKit::unite(myobj_WGBS_tail_sub, destrand=FALSE)
meth_WGBS_tail_sub
#n=5 7,775,994 CpGs

getMethylationStats(myobj[[2]],plot=FALSE,both.strands=FALSE)

# Get a histogram of the methylation percentage per sample
par(mfrow=c(3,3))
getMethylationStats(myobj_WGBS_tail,plot=TRUE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[4]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[6]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[8]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[10]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[11]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[16]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[21]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getMethylationStats(myobj_WGBS_tail[[26]],plot=TRUE,labels=FALSE,both.strands=FALSE)

# Get a histogram of the read coverage per sample
par(mfrow=c(2,5))
getCoverageStats(myobj_WGBS_tail[[2]],plot=TRUE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[4]],plot=TRUE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[6]],plot=TRUE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[8]],plot=TRUE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[10]],plot=TRUE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[16]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[18]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[21]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[26]],plot=TRUE,labels=FALSE,both.strands=FALSE)
getCoverageStats(myobj_WGBS_tail[[29]],plot=TRUE,labels=FALSE,both.strands=FALSE)

par(mfrow=c(1,1))
PCASamples(meth_WGBS_tail)

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_WGBS_tail, file = "meth_WGBS_tail.rds")
meth_WGBS_tail <- readRDS("meth_WGBS_tail.rds")

#WGBS blood####
file.paths <- list.files(path = "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/subset (parents)", 
                         pattern = "*.cov.gz$", full.names = TRUE)
file.list <- as.list(file.paths)

file.vector <- unlist(file.list)

# Step 2: Extract base names
sample.list <- gsub("\\.deduplicated|\\.bismark\\.cov\\.gz", "",basename(file.vector))
sample.list <- gsub("\\_pe$","",sample.list)
# Check the result
sample.list<-unlist(sample.list)
sample.list<-as.list(sample.list)

myobj_WGBS_blood<- methRead(file.list,
                       sample.id=sample.list,
                      pipeline = "bismarkCoverage",
                       assembly="rLacAgi1",
                       treatment=c(1,0,1,0,1),
                      mincov = 5,
                      header=FALSE)


class(myobj_WGBS_blood)

meth_WGBS_blood=unite(myobj_WGBS_blood, destrand=FALSE)
#~21M C's in the genome
#5x 9,135,636 /21M C's
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_WGBS_blood, file = "meth_WGBS_blood.rds")
meth_WGBS_blood <- readRDS("meth_WGBS_blood.gr.rds")

####RRBS BLOOD####
file.paths.1 <- list.files(path = "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz", 
                         pattern = "*.bismark.cov.gz$", full.names = TRUE)
file.list.1 <- as.list(file.paths.1)

file.paths.2 <- list.files(path = "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz 2025", 
                           pattern = "*.bismark.cov.gz$", full.names = TRUE)
file.list.2 <- as.list(file.paths.2)

file.list <- merge(file.list.1,file.list.2)
#immune_data
immune_data<- fread("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/RRBS_immune_2024_2025_details.csv")

file.vector <- unlist(file.list)
#"\\.sam|
# Step 2: Extract base names
sample.list <- gsub("\\_pe.sam|\\.bismark\\.cov\\.gz", "",basename(file.vector))
# Check the result
sample.list<-unlist(sample.list)
sample.list<-as.list(sample.list)
immune_data_filtered <- immune_data[immune_data$Sample_Name %in% sample.list, ]
# Step 2: Match the INJECTION data and create the injection column in immune_data_filtered
immune_data_filtered$injection <- immune_data_filtered$INJECTION[match(immune_data_filtered$Sample_Name, sample.list)]
# Check the results
print(sample.list)
print(immune_data_filtered)
immune_data_filtered$injection<-immune_data_filtered$INJECTION[match(sample.list, immune_data_filtered$Sample_Name)]
injection_binary_comma <- paste(ifelse(immune_data_filtered$injection == "I", 1, 0), collapse = ",")

# Print the result
#print(injection_binary_comma)
#c(1,0,0,1,0,0,1,1,1,1,0,1,1,0,0,0,1,1,1,0,1,1,1,1,1,0,1,0,1,0,0,0,1,0,1,0,0,0,1,1,1,0),
#use this for the treatment aspect
immune_data_filtered$sex<-immune_data_filtered$SEX[match(sample.list, immune_data_filtered$Sample_Name)]
sex_binary_comma <- paste(ifelse(immune_data_filtered$sex == "M", 1, 0), collapse = ",")
# Print the result
print(sex_binary_comma)
#c(1,0,1,0,1,1,1,0,1,0,0,0,1,1,1,1,0,0,0,0,1,0,1,0,0,0,1,1,1,0,0,1,0,1,0,1,0,1,0,0,1,1,1,1),
#use this for the treatment aspect
#encountered lots of issues with lists for this function, make sure file.list and sample.list are in the correct format

sex.numeric <- as.numeric(factor(immune_data_filtered$SEX, levels = c("M", "F"))) - 1


myobj_RRBS_blood <- methRead(file.list,
                  sample.id=sample.list,
                  pipeline = "bismarkCoverage",
                  assembly="rLacAgi1",
                  treatment= sex.numeric,
                  mincov = 5,
                  header=FALSE)

meth_RRBS_blood=unite(myobj_RRBS_blood, destrand=FALSE)
#n=81 554,142 C's 5x
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_RRBS_blood, file = "meth_RRBS_blood.rds")
meth_RRBS_blood <- readRDS("meth_RRBS_blood.rds")
# Subset first 5 samples
keep_idx <- 1:5

file.list.sub <- file.list[keep_idx]
sample.list.sub <- sample.list[keep_idx]

immune_data_filtered.sub <- immune_data_filtered[keep_idx, ]

sex.numeric.sub <- as.numeric(
  factor(immune_data_filtered.sub$SEX, levels = c("M", "F"))
) - 1

# Re-run methylation reading
myobj_RRBS_blood_sub <- methRead(
  file.list.sub,
  sample.id = sample.list.sub,
  pipeline = "bismarkCoverage",
  assembly = "rLacAgi1",
  treatment = sex.numeric.sub,
  mincov = 5,
  header = FALSE
)
meth_RRBS_blood_sub=methylKit::unite(myobj_RRBS_blood_sub, destrand=FALSE)
meth_RRBS_blood_sub
#n=5 1,126,203 CpGs

####RRBS_tail####
file.paths <- list.files(path = "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/RRBS cov.gz 2025", 
                           pattern = "*.bismark.cov.gz$", full.names = TRUE)
file.list <- as.list(file.paths)

#temp_data
temp_data<- fread("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/RRBS_temp_incubation_exp_2025.csv")

file.vector <- unlist(file.list)
#"\\.sam|
# Step 2: Extract base names
sample.list <- gsub("\\_pe.sam|\\.bismark\\.cov\\.gz", "",basename(file.vector))
# Check the result
sample.list<-unlist(sample.list)
sample.list<-as.list(sample.list)
temp_data_filtered <- temp_data[temp_data$Sample_Name %in% sample.list, ]
#match the order of the sample.list
temp_data_filtered<-temp_data_filtered[match(sample.list, temp_data_filtered$Sample_Name)]
print(temp_data_filtered)
print(sample.list)

sex.numeric <- as.numeric(factor(temp_data_filtered$SEX, levels = c("M", "F"))) - 1


myobj_RRBS_tail <- methRead(file.list,
                       sample.id=sample.list,
                       pipeline = "bismarkCoverage",
                       assembly="rLacAgi1",
                       treatment= sex.numeric,
                       mincov = 5,
                       header=FALSE)

meth_RRBS_tail=unite(myobj_RRBS_tail, destrand=FALSE)
#1,334,010 C's 5x
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_RRBS_tail, file = "meth_RRBS_tail.rds")
meth_RRBS_tail <- readRDS("meth_RRBS_tail.rds")



#####generating percentage mtrix scores manually with average coverage data#####

#WGBS_tail#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_WGBS_tail, file = "meth_WGBS_tail.rds")
meth_WGBS_tail <- readRDS("meth_WGBS_tail.rds")
meth_WGBS_tail
meth_WGBS_tail <- as(meth_WGBS_tail, "GRanges")
meth_WGBS_tail

# Identify the numCs and numTs columns
numCs_cols <- grep("^numCs", colnames(mcols(meth_WGBS_tail)), value = TRUE)
numTs_cols <- grep("^numTs", colnames(mcols(meth_WGBS_tail)), value = TRUE)

# Convert to numeric matrices
numCs_mat <- as.matrix(mcols(meth_WGBS_tail)[, numCs_cols])
numTs_mat <- as.matrix(mcols(meth_WGBS_tail)[, numTs_cols])

# Calculate per-sample methylation percentages
meth_per_sample <- (numCs_mat / (numCs_mat + numTs_mat)) * 100

# Add these as new columns to the GRanges object
colnames(meth_per_sample) <- gsub("^numCs", "score_", numCs_cols)
mcols(meth_WGBS_tail)[, colnames(meth_per_sample)] <- meth_per_sample

# Calculate mean methylation across all samples (already done before)
mcols(meth_WGBS_tail)$score <- rowMeans(meth_per_sample, na.rm = TRUE)

# Identify coverage columns and calculate mean coverage (you already had this)
coverage_cols <- grep("^coverage", colnames(mcols(meth_WGBS_tail)), value = TRUE)
coverage_mat <- as.matrix(mcols(meth_WGBS_tail)[, coverage_cols])
mcols(meth_WGBS_tail)$coverage <- rowMeans(coverage_mat, na.rm = TRUE)

# Now meth_WGBS_tail has a new column 'mean_coverage'
meth_WGBS_tail
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_WGBS_tail, file = "meth_WGBS_tail.gr.rds")

#WGBS#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_WGBS_blood, file = "meth_WGBS_blood.rds")
meth_WGBS_blood <- readRDS("meth_WGBS_blood.rds")
meth_WGBS_blood
meth_WGBS_blood <- as(meth_WGBS_blood, "GRanges")
meth_WGBS_blood

# Identify the numCs and numTs columns
numCs_cols <- grep("^numCs", colnames(mcols(meth_WGBS_blood)), value = TRUE)
numTs_cols <- grep("^numTs", colnames(mcols(meth_WGBS_blood)), value = TRUE)

# Convert to numeric matrices
numCs_mat <- as.matrix(mcols(meth_WGBS_blood)[, numCs_cols])
numTs_mat <- as.matrix(mcols(meth_WGBS_blood)[, numTs_cols])

# Calculate per-sample methylation percentages
meth_per_sample <- (numCs_mat / (numCs_mat + numTs_mat)) * 100

# Add these as new columns to the GRanges object
colnames(meth_per_sample) <- gsub("^numCs", "score_", numCs_cols)
mcols(meth_WGBS_blood)[, colnames(meth_per_sample)] <- meth_per_sample

# Calculate mean methylation across all samples (already done before)
mcols(meth_WGBS_blood)$score <- rowMeans(meth_per_sample, na.rm = TRUE)

# Identify coverage columns and calculate mean coverage (you already had this)
coverage_cols <- grep("^coverage", colnames(mcols(meth_WGBS_blood)), value = TRUE)
coverage_mat <- as.matrix(mcols(meth_WGBS_blood)[, coverage_cols])
mcols(meth_WGBS_blood)$coverage <- rowMeans(coverage_mat, na.rm = TRUE)

# Now meth_WGBS_blood has a new column 'mean_coverage'
meth_WGBS_blood
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_WGBS_blood, file = "meth_WGBS_blood.gr.rds")

#RRBS_blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_RRBS_blood, file = "meth_RRBS_blood.rds")
meth_RRBS_blood <- readRDS("meth_RRBS_blood.rds")
meth_RRBS_blood
meth_RRBS_blood <- as(meth_RRBS_blood, "GRanges")
meth_RRBS_blood

# Identify the numCs and numTs columns
numCs_cols <- grep("^numCs", colnames(mcols(meth_RRBS_blood)), value = TRUE)
numTs_cols <- grep("^numTs", colnames(mcols(meth_RRBS_blood)), value = TRUE)

# Convert to numeric matrices
numCs_mat <- as.matrix(mcols(meth_RRBS_blood)[, numCs_cols])
numTs_mat <- as.matrix(mcols(meth_RRBS_blood)[, numTs_cols])

# Calculate per-sample methylation percentages
meth_per_sample <- (numCs_mat / (numCs_mat + numTs_mat)) * 100

# Add these as new columns to the GRanges object
colnames(meth_per_sample) <- gsub("^numCs", "score_", numCs_cols)
mcols(meth_RRBS_blood)[, colnames(meth_per_sample)] <- meth_per_sample

# Calculate mean methylation across all samples (already done before)
mcols(meth_RRBS_blood)$score <- rowMeans(meth_per_sample, na.rm = TRUE)

# Identify coverage columns and calculate mean coverage (you already had this)
coverage_cols <- grep("^coverage", colnames(mcols(meth_RRBS_blood)), value = TRUE)
coverage_mat <- as.matrix(mcols(meth_RRBS_blood)[, coverage_cols])
mcols(meth_RRBS_blood)$coverage <- rowMeans(coverage_mat, na.rm = TRUE)

# Now meth_RRBS_blood has a new column 'mean_coverage'
meth_RRBS_blood
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_RRBS_blood, file = "meth_RRBS_blood.gr.rds")
min(meth_RRBS_blood$coverage, na.rm = TRUE)
max(meth_RRBS_blood$coverage, na.rm = TRUE)


#RRBS_tail#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
#saveRDS(meth_RRBS_tail, file = "meth_RRBS_tail.rds")
meth_RRBS_tail <- readRDS("meth_RRBS_tail.rds")
meth_RRBS_tail
meth_RRBS_tail <- as(meth_RRBS_tail, "GRanges")
meth_RRBS_tail

# Identify the numCs and numTs columns
numCs_cols <- grep("^numCs", colnames(mcols(meth_RRBS_tail)), value = TRUE)
numTs_cols <- grep("^numTs", colnames(mcols(meth_RRBS_tail)), value = TRUE)

# Convert to numeric matrices
numCs_mat <- as.matrix(mcols(meth_RRBS_tail)[, numCs_cols])
numTs_mat <- as.matrix(mcols(meth_RRBS_tail)[, numTs_cols])

# Calculate per-sample methylation percentages
meth_per_sample <- (numCs_mat / (numCs_mat + numTs_mat)) * 100

# Add these as new columns to the GRanges object
colnames(meth_per_sample) <- gsub("^numCs", "score_", numCs_cols)
mcols(meth_RRBS_tail)[, colnames(meth_per_sample)] <- meth_per_sample

# Calculate mean methylation across all samples (already done before)
mcols(meth_RRBS_tail)$score <- rowMeans(meth_per_sample, na.rm = TRUE)

# Identify coverage columns and calculate mean coverage (you already had this)
coverage_cols <- grep("^coverage", colnames(mcols(meth_RRBS_tail)), value = TRUE)
coverage_mat <- as.matrix(mcols(meth_RRBS_tail)[, coverage_cols])
mcols(meth_RRBS_tail)$coverage <- rowMeans(coverage_mat, na.rm = TRUE)

# Now meth_RRBS_tail has a new column 'mean_coverage'
meth_RRBS_tail
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(meth_RRBS_tail, file = "meth_RRBS_tail.gr.rds")
min(meth_RRBS_tail$coverage, na.rm = TRUE)
max(meth_RRBS_tail$coverage, na.rm = TRUE)


######generating percentage matrix scores using methylkit (caviate is no coverage data#####
#WGBS#

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
#saveRDS(meth_WGBS, file = "meth_WGBS.rds")
meth_WGBS <- readRDS("meth_WGBS.rds")
meth_WGBS

meth_WGBS<-percMethylation(meth_WGBS,rowids = TRUE)
head(meth_WGBS)
# Step 1: Extract coordinate info from row names
coords <- rownames(meth_WGBS)
coords_split <- do.call(rbind, strsplit(coords, "\\."))

# Combine first two parts into the real chromosome name
seqnames <- paste(coords_split[,1], coords_split[,2], sep = ".")
starts   <- as.integer(coords_split[,3])
ends     <- as.integer(coords_split[,4])

# Step 2: Build GRanges
meth_WGBS.gr <- GRanges(
  seqnames = seqnames,
  ranges = IRanges(start = starts, end = ends),
  strand = "*"  # assuming no strand info
)

# Step 3: Add methylation percentage data
mcols(meth_WGBS.gr) <- as.data.frame(meth_WGBS)
meth_WGBS.gr
mean_meth <- rowMeans(as.data.frame(mcols(meth_WGBS.gr)), na.rm = TRUE)

# Store as the 'score' column
score(meth_WGBS.gr) <- mean_meth
meth_WGBS.gr
meth_WGBS<-meth_WGBS.gr
meth_WGBS

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
saveRDS(meth_WGBS.gr, file = "meth_WGBS.gr.rds")


#WGBS_blood#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
#saveRDS(meth_WGBS_blood, file = "meth_WGBS_blood.rds")
meth_WGBS_blood <- readRDS("meth_WGBS_blood.rds")
meth_WGBS <- readRDS("meth_WGBS.gr.rds")

#WGBS_blood#
meth_WGBS_blood<-percMethylation(meth_WGBS_blood,rowids = TRUE)
head(meth_WGBS_blood)
# Step 1: Extract coordinate info from row names
coords <- rownames(meth_WGBS_blood)
coords_split <- do.call(rbind, strsplit(coords, "\\."))

# Combine first two parts into the real chromosome name
seqnames <- paste(coords_split[,1], coords_split[,2], sep = ".")
starts   <- as.integer(coords_split[,3])
ends     <- as.integer(coords_split[,4])

# Step 2: Build GRanges
meth_WGBS_blood.gr <- GRanges(
  seqnames = seqnames,
  ranges = IRanges(start = starts, end = ends),
  strand = "*"  # assuming no strand info
)

# Step 3: Add methylation percentage data
mcols(meth_WGBS_blood.gr) <- as.data.frame(meth_WGBS_blood)
meth_WGBS_blood.gr
mean_meth <- rowMeans(as.data.frame(mcols(meth_WGBS_blood.gr)), na.rm = TRUE)

# Store as the 'score' column
score(meth_WGBS_blood.gr) <- mean_meth
meth_WGBS_blood.gr
meth_WGBS_blood<-meth_WGBS_blood.gr
meth_WGBS_blood

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
saveRDS(meth_WGBS_blood.gr, file = "meth_WGBS_blood.gr.rds")


#RRBS#
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
#saveRDS(meth_RRBS, file = "meth_RRBS.rds")
meth_RRBS <- readRDS("meth_RRBS.rds")


meth_RRBS<-percMethylation(meth_RRBS,rowids = TRUE)
head(meth_RRBS)
# Step 1: Extract coordinate info from row names
coords <- rownames(meth_RRBS)
coords_split <- do.call(rbind, strsplit(coords, "\\."))

# Combine first two parts into the real chromosome name
seqnames <- paste(coords_split[,1], coords_split[,2], sep = ".")
starts   <- as.integer(coords_split[,3])
ends     <- as.integer(coords_split[,4])

# Step 2: Build GRanges
meth_RRBS.gr <- GRanges(
  seqnames = seqnames,
  ranges = IRanges(start = starts, end = ends),
  strand = "*"  # assuming no strand info
)

# Step 3: Add methylation percentage data
mcols(meth_RRBS.gr) <- as.data.frame(meth_RRBS)
meth_RRBS.gr
mean_meth <- rowMeans(as.data.frame(mcols(meth_RRBS.gr)), na.rm = TRUE)

# Store as the 'score' column
score(meth_RRBS.gr) <- mean_meth
meth_RRBS.gr
meth_RRBS<-meth_RRBS.gr
meth_RRBS

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
saveRDS(meth_RRBS.gr, file = "meth_RRBS.gr.rds")


###TEs####

##read in repeatmasker
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/")
RM_repeatmodfamilies.out <- fread("GCF_009819535.1_rLacAgi1.pri_genomic.fna.out", fill=TRUE, skip=3)
head(RM_repeatmodfamilies.out)
nrow(RM_repeatmodfamilies.out)

RM_repeatmodfamilies.out

##
RM_repeatmod.all <- data.frame(chr=RM_repeatmodfamilies.out$V5,
                               start=RM_repeatmodfamilies.out$V6,
                               end=RM_repeatmodfamilies.out$V7,
                               strand=RM_repeatmodfamilies.out$V9,
                               sw=RM_repeatmodfamilies.out$V1,
                               rept=RM_repeatmodfamilies.out$V10,
                               class=RM_repeatmodfamilies.out$V11)
head(RM_repeatmod.all)

RM_repeatmod.all$strand <- ifelse(RM_repeatmod.all$strand == "C", "-", 
                                  RM_repeatmod.all$strand)

head(RM_repeatmod.all)
rm.gr <- GRanges(
  seqnames = RM_repeatmod.all$chr,
  ranges = IRanges(
    start = RM_repeatmod.all$start,
    end   = RM_repeatmod.all$end
  )
)

mcols(rm.gr)$rept  <- RM_repeatmod.all$rept
mcols(rm.gr)$class <- RM_repeatmod.all$class
mcols(rm.gr)$sw <- RM_repeatmod.all$sw
rm.gr


# Extract metadata
repeats_all_df <- as.data.frame(mcols(rm.gr))

# Split class column into superclass and family
repeats_split <- repeats_all_df %>%
  separate(class, into = c("Order", "Superfamily"), sep = "/", fill = "right")

# Check result
head(repeats_split)

rm.gr

# Add new metadata columns to rm.gr
mcols(rm.gr)$Order <- repeats_split$Order
mcols(rm.gr)$Superfamily     <- repeats_split$Superfamily

rm.gr

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(rm.gr, file = "rm.gr.rds")



head(RM_repeatmod.all)
rm_strand_aware.gr <- GRanges(
  seqnames = RM_repeatmod.all$chr,
  ranges = IRanges(
    start = RM_repeatmod.all$start,
    end   = RM_repeatmod.all$end
  ),
  strand = RM_repeatmod.all$strand
)

mcols(rm_strand_aware.gr)$sw <- RM_repeatmod.all$sw
mcols(rm_strand_aware.gr)$rept  <- RM_repeatmod.all$rept
mcols(rm_strand_aware.gr)$class <- RM_repeatmod.all$class
rm_strand_aware.gr


# Extract metadata
repeats_all_df <- as.data.frame(mcols(rm_strand_aware.gr))

# Split class column into superclass and family
repeats_split <- repeats_all_df %>%
  separate(class, into = c("Order", "Superfamily"), sep = "/", fill = "right")

# Check result
head(repeats_split)

rm_strand_aware.gr

# Add new metadata columns to rm.gr
mcols(rm_strand_aware.gr)$Order <- repeats_split$Order
mcols(rm_strand_aware.gr)$Superfamily     <- repeats_split$Superfamily

rm_strand_aware.gr

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(rm_strand_aware.gr, file = "rm_strand_aware.gr.rds")



###RNAseq####
expression_counts<-read.delim("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RNAseq immune 2023_2024_2025/R_scripts/count_data/Immune_2023_2024_combined_count_data.txt",header=T, row.names = 1)

# Create a new column called "score" containing the row means
expression_counts$score <- rowMeans(expression_counts)

summary(expression_counts$score)

# Scale the 'score' column to a 0–100 range
expression_counts$score_perecntage <- 100 * (
  (expression_counts$score - min(expression_counts$score)) /
    (max(expression_counts$score) - min(expression_counts$score))
)


hist(log(expression_counts$score))

# Step 2: Log-transform
expression_counts$log_score <- log2(expression_counts$score+1)

# Step 3: Standardize
expression_counts$z_score <- as.numeric(scale(expression_counts$log_score))
summary(expression_counts$z_score)
summary(expression_counts$log_score)
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(expression_counts, file = "expression_counts.rds")


#introns exons#
library(GenomicFeatures)
setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/")


#BiocManager::install("txdbmaker")
library(txdbmaker)
txdb <- makeTxDbFromGFF("GCF_009819535.1_rLacAgi1.pri_genomic.gff")

# Get exons by transcript
exons_by_tx <- exonsBy(txdb, by = "tx")

# Get introns by transcript
introns_by_tx <- intronsByTranscript(txdb, use.names = TRUE)

# Flatten into GRanges if needed
gff.introns.gr <- unlist(introns_by_tx)
gff.introns.gr
gff.exons.gr   <- unlist(exonsBy(txdb, by = "tx"))
gff.exons.gr
gff

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(gff.exons.gr, file = "gff.exons.gr.rds")
gff.exons.gr <- readRDS("gff.exons.gr.rds")

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS")
saveRDS(gff.introns.gr, file = "gff.introns.gr.rds")
gff.introns.gr <- readRDS("gff.introns.gr.rds")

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
# Total length of all CpG islands
total_cpg_width <- sum(width(cpg_islands.gr))

# Print result
total_cpg_width

#fix the width to 8200#
# Combine and clean up
cpg_islands_up_down.gr <- resize(
  cpg_islands.gr,
  width = 8200,  
  fix = "center",
  ignore.strand = TRUE
)
summary(cpg_islands_up_down.gr@ranges@width)


