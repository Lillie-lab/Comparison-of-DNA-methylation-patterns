# ============================================================
# Methylome Characterization: Coverage, Genomic Distribution,
# and Methylation Profiles across PacBio, WGBS, and RRBS
# ============================================================

# ---- Libraries ----
library(BiocManager)
library(methylKit)
library(genomation)
library(GenomicRanges)
library(data.table)
library(ggplot2)
library(reshape2)
library(dplyr)
library(regioneR)
library(gridExtra)
library(grid)
library(stringr)
library(ggrepel)
library(tidyr)
library(plyranges)
library(Biostrings)

# ============================================================
# 1. Load Data
# ============================================================

rds_dir <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/characterizing methylome project/RDS"

pb.gr           <- readRDS(file.path(rds_dir, "pb.gr.rds"))
meth_WGBS_tail  <- readRDS(file.path(rds_dir, "meth_WGBS_tail.gr.rds"))
meth_WGBS_blood <- readRDS(file.path(rds_dir, "meth_WGBS_blood.gr.rds"))
meth_RRBS_blood <- readRDS(file.path(rds_dir, "meth_RRBS_blood.gr.rds"))
meth_RRBS_tail  <- readRDS(file.path(rds_dir, "meth_RRBS_tail.gr.rds"))
rm.gr           <- readRDS(file.path(rds_dir, "rm.gr.rds"))
gff.introns.gr  <- readRDS(file.path(rds_dir, "gff.introns.gr.rds"))
gff.exons.gr    <- readRDS(file.path(rds_dir, "gff.exons.gr.rds"))

# ============================================================
# 2. Repeat Element Annotation
# ============================================================

repeat.gr <- rm.gr[mcols(rm.gr)$Order %in% c("Simple_repeat", "Low_complexity")]
TE.gr     <- rm.gr[!(mcols(rm.gr)$Order %in% c("Simple_repeat", "Low_complexity"))]
major_classes <- c("DNA", "LINE", "LTR", "SINE", "Unknown")
TE.gr <- TE.gr[mcols(TE.gr)$Order %in% major_classes]
TE.gr     <- TE.gr[TE.gr$sw > 225]
table(TE.gr$Order)

# ============================================================
# 3. Gene Annotations
# ============================================================

gff_dir  <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/"
gff      <- read.delim(file.path(gff_dir, "GCF_009819535.1_rLacAgi1.pri_genomic.gff"),
                       fill = TRUE, comment.char = "#", header = FALSE)
names(gff) <- c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attribute")

gff.genes <- gff[gff$feature == "gene", ]
gff.genes$genename <- gsub(".*-", "", gsub(";.*", "", gff.genes$attribute))
gff.genes$GeneID   <- gsub(";.*.", "", gsub(".*GeneID:", "", gff.genes$attribute))
gff.genes$biotype  <- gsub("=.*.", "", gsub(".*gene_biotype=", "", gff.genes$attribute))

gff.genes.gr <- GRanges(
  seqnames  = gff.genes$chr,
  ranges    = IRanges(start = gff.genes$start, end = gff.genes$end),
  strand    = gff.genes$strand,
  gene_id   = gff.genes$GeneID,
  gene_name = gff.genes$genename,
  biotype   = gff.genes$biotype
)

# Filter: protein-coding, named genes only
gff.genes.gr <- gff.genes.gr[gff.genes.gr$biotype == "protein_coding"]
gff.genes.gr <- gff.genes.gr[!grepl("LOC", gff.genes.gr$gene_name)]
gff.genes.gr <- gff.genes.gr[!grepl("^[0-9]+$", gff.genes.gr$gene_name)]

# Genomic feature windows
gff.gene.bodies.gr     <- resize(gff.genes.gr, width = pmax(width(gff.genes.gr) - 50, 0), fix = "end")
gff.genes.TSS.gr       <- promoters(gff.genes.gr, upstream = 50, downstream = 50)
gff.genes.promoters.gr <- promoters(gff.genes.TSS.gr, upstream = 2950, downstream = 0)

# ============================================================
# 4. CpG Islands
# ============================================================

setwd("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/genome")
#generated with EMBOSS software By default, cpgplot defines a CpG island as a region where, over an average of 10 windows and not less than 200 bases, the calculated (%G + %C) content is over 50% and the calculated Observed/Expected ratio is over 0.6. These conditions can be modified by setting the values of the appropriate parameters.

# Read the file
lines <- readLines("EMBOSS CpG island outfile.txt")

chrom_lines <- grep("^\\w+\\.\\d+ from", lines)
seqnames <- starts <- ends <- c()

for (i in seq_along(chrom_lines)) {
  chr_line   <- lines[chrom_lines[i]]
  chr_name   <- str_extract(chr_line, "^\\w+\\.\\d+")
  start_line <- chrom_lines[i] + 4
  end_line   <- ifelse(i < length(chrom_lines), chrom_lines[i + 1] - 1, length(lines))
  block      <- lines[start_line:end_line]
  matches    <- str_match(block, "Length\\s+\\d+\\s+\\((\\d+)\\.\\.(\\d+)\\)")
  valid      <- complete.cases(matches)
  if (any(valid)) {
    starts   <- c(starts,   as.numeric(matches[valid, 2]))
    ends     <- c(ends,     as.numeric(matches[valid, 3]))
    seqnames <- c(seqnames, rep(chr_name, sum(valid)))
  }
}

cpg_islands.gr <- GRanges(
  seqnames = seqnames,
  ranges   = IRanges(start = starts, end = ends),
  strand   = "*"
)

# ============================================================
# 5. Merge WGBS and RRBS Samples
# ============================================================

meth_WGBS_merged <- c(meth_WGBS_blood, meth_WGBS_tail) %>%
  reduce_ranges(
    score    = mean(score, na.rm = TRUE),
    coverage = mean(coverage, na.rm = TRUE)
  )

meth_RRBS_merged <- c(meth_RRBS_blood, meth_RRBS_tail) %>%
  reduce_ranges(
    score    = mean(score, na.rm = TRUE),
    coverage = mean(coverage, na.rm = TRUE)
  )

# ============================================================
# 6. Genomic Feature Annotation Helper
# ============================================================

annotate_category <- function(gr, TSS, promoters, bodies, cgi, TEs, repeats) {
  gr$category <- "Other"
  
  hits <- findOverlaps(gr, TSS)
  gr$category[queryHits(hits)] <- "TSS"
  
  for (feature in list(list(promoters, "Promoter"),
                       list(bodies,    "Gene Body"),
                       list(cgi,       "CpG Island"),
                       list(TEs,       "TE"),
                       list(repeats,   "Non-TE repeat"))) {
    idx  <- gr$category == "Other"
    hits <- findOverlaps(gr[idx], feature[[1]])
    gr$category[idx][queryHits(hits)] <- feature[[2]]
  }
  gr
}

pb.gr            <- annotate_category(pb.gr, gff.genes.TSS.gr, gff.genes.promoters.gr,
                                      gff.gene.bodies.gr, cpg_islands.gr, TE.gr, repeat.gr)
meth_WGBS_merged <- annotate_category(meth_WGBS_merged, gff.genes.TSS.gr, gff.genes.promoters.gr,
                                      gff.gene.bodies.gr, cpg_islands.gr, TE.gr, repeat.gr)
meth_RRBS_merged <- annotate_category(meth_RRBS_merged, gff.genes.TSS.gr, gff.genes.promoters.gr,
                                      gff.gene.bodies.gr, cpg_islands.gr, TE.gr, repeat.gr)

# ============================================================
# 7. Coverage Distribution (Panel a)
# ============================================================

cap <- 150

df_cov <- data.frame(
  coverage = c(
    pmin(mcols(pb.gr)$coverage,           cap),
    pmin(mcols(meth_WGBS_tail)$coverage,  cap),
    pmin(mcols(meth_WGBS_blood)$coverage, cap),
    pmin(mcols(meth_RRBS_tail)$coverage,  cap),
    pmin(mcols(meth_RRBS_blood)$coverage, cap)
  ),
  Technology = factor(c(
    rep("PacBio", length(pb.gr)),
    rep("WGBS",   length(meth_WGBS_tail)),
    rep("WGBS",   length(meth_WGBS_blood)),
    rep("RRBS",   length(meth_RRBS_tail)),
    rep("RRBS",   length(meth_RRBS_blood))
  ), levels = c("PacBio", "WGBS", "RRBS"))
)

p1 <- ggplot(df_cov, aes(x = coverage, fill = Technology)) +
  geom_density(alpha = 0.9, size = 1.2, adjust = 1.5, color = "black") +
  coord_cartesian(xlim = c(5, 150)) +
  scale_fill_brewer(palette = "Set3") +
  theme_minimal(base_size = 28) +
  labs(x = "Coverage", y = "Density") +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))

# ============================================================
# 8. Genomic Feature Pie Charts (Panel b)
# ============================================================

feature_levels <- c("TSS", "Promoter", "Gene Body", "CpG Island", "TE", "Non-TE repeat", "Other")

make_category_df <- function(gr, dataset_label) {
  df <- as.data.frame(table(gr$category))
  colnames(df) <- c("Category", "Count")
  df$percent  <- round(100 * df$Count / sum(df$Count), 1)
  df$Dataset  <- dataset_label
  df$Category <- factor(df$Category, levels = feature_levels)
  df
}

category_counts_all <- bind_rows(
  make_category_df(pb.gr,            "PacBio"),
  make_category_df(meth_RRBS_merged, "RRBS"),
  make_category_df(meth_WGBS_merged, "WGBS")
)

category_counts_all$Dataset <- factor(category_counts_all$Dataset,
                                      levels = c("PacBio", "WGBS", "RRBS"))

custom_labels <- c(
  "PacBio" = "PacBio\n(~20.5M CpGs)",
  "WGBS"   = "WGBS\n(~7.5M CpGs)",
  "RRBS"   = "RRBS\n(~800K CpGs)"
)

p2 <- ggplot(category_counts_all, aes(x = "", y = percent, fill = Category)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  scale_fill_brewer() +
  facet_wrap(~ Dataset, labeller = labeller(Dataset = custom_labels)) +
  theme_void(base_size = 28) +
  ggtitle("CpG Overlaps") +
  labs(fill = "Genomic Feature")

# ============================================================
# 9. CpG Capture per Genomic Feature (Panel c)
# ============================================================

genome_fna_dir <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/genome"
genome         <- readDNAStringSet(file.path(genome_fna_dir, "GCF_009819535.1_rLacAgi1.pri_genomic.fna"))

cpg_gr_list <- lapply(seq_along(genome), function(i) {
  GRanges(
    seqnames = names(genome)[i],
    ranges   = IRanges(start(matchPattern("CG", genome[[i]])), width = 1)
  )
})
genome_cpgs <- unlist(GRangesList(cpg_gr_list))
seqlevels(genome_cpgs) <- sub(" .*", "", seqlevels(genome_cpgs))

genome_cpgs <- annotate_category(genome_cpgs, gff.genes.TSS.gr, gff.genes.promoters.gr,
                                 gff.gene.bodies.gr, cpg_islands.gr, TE.gr, repeat.gr)

genome_counts <- as.data.frame(table(genome_cpgs$category))
colnames(genome_counts) <- c("category", "genome_CpGs")

make_captured_df <- function(gr, dataset_label) {
  df <- as.data.frame(table(gr$category))
  colnames(df) <- c("category", "captured")
  df$Dataset <- dataset_label
  df
}

capture_summary <- bind_rows(
  make_captured_df(pb.gr,            "PacBio"),
  make_captured_df(meth_WGBS_merged, "WGBS"),
  make_captured_df(meth_RRBS_merged, "RRBS")
) %>%
  left_join(genome_counts, by = "category") %>%
  mutate(percent_captured = 100 * captured / genome_CpGs)

capture_summary$Dataset  <- factor(capture_summary$Dataset, levels = c("PacBio", "WGBS", "RRBS"))
capture_summary$category <- factor(capture_summary$category, levels = feature_levels)

cpg_cap <- ggplot(capture_summary, aes(category, percent_captured, fill = Dataset)) +
  geom_col(color = "black") +
  facet_wrap(~ Dataset) +
  scale_fill_brewer(palette = "Set3") +
  theme_minimal(base_size = 28) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  labs(x = "Genomic feature", y = "CpGs captured (%)")

# ============================================================
# 10. Methylation Distribution by Genomic Feature (Panel d)
# ============================================================

meth_all <- bind_rows(
  data.frame(score = pb.gr$score,            category = pb.gr$category,            dataset = "PacBio"),
  data.frame(score = meth_WGBS_merged$score, category = meth_WGBS_merged$category, dataset = "WGBS"),
  data.frame(score = meth_RRBS_merged$score, category = meth_RRBS_merged$category, dataset = "RRBS")
)

meth_binned <- meth_all %>%
  mutate(
    bin = cut(
      score,
      breaks        = seq(0, 100, by = 20),
      include.lowest = TRUE,
      right          = FALSE,
      labels         = paste0(seq(0, 80, by = 20), "-", seq(20, 100, by = 20))
    )
  ) %>%
  group_by(dataset, category, bin) %>%
  summarise(n = dplyr::n(), .groups = "drop_last") %>%
  mutate(percent = n / sum(n) * 100) %>%
  ungroup()

meth_binned$category <- factor(meth_binned$category, levels = feature_levels)
meth_binned$dataset  <- factor(meth_binned$dataset, levels = c("PacBio", "WGBS", "RRBS"))

p3 <- ggplot(meth_binned, aes(x = bin, y = percent, fill = dataset)) +
  geom_col(position = "dodge", color = "black") +
  facet_wrap(~ category, scales = "free_y", nrow = 1) +
  scale_fill_brewer(palette = "Set3") +
  labs(x = "CpG Methylation (%)", y = "Percentage of CpGs") +
  theme_bw(base_size = 28) +
  coord_cartesian(ylim = c(0, 100)) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    strip.text   = element_text(face = "bold"),
    legend.position = "none",
    strip.placement  = "top"
  )

# ============================================================
# 11. Summary Table
# ============================================================

meth_region_summary <- meth_all %>%
  group_by(dataset, category) %>%
  summarise(
    mean_methylation   = mean(score, na.rm = TRUE),
    median_methylation = median(score, na.rm = TRUE),
    n_CpGs             = dplyr::n(),
    .groups = "drop"
  )

all_cpg_summary <- meth_all %>%
  group_by(dataset) %>%
  summarise(
    category           = "All CpGs",
    mean_methylation   = mean(score, na.rm = TRUE),
    median_methylation = median(score, na.rm = TRUE),
    n_CpGs             = dplyr::n(),
    .groups = "drop"
  )

meth_region_summary <- bind_rows(meth_region_summary, all_cpg_summary)
meth_region_summary$category <- factor(meth_region_summary$category,
                                       levels = c("All CpGs", feature_levels))

meth_region_table <- meth_region_summary %>%
  select(dataset, category, mean_methylation) %>%
  pivot_wider(names_from = dataset, values_from = mean_methylation) %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))

print(meth_region_table, n = 24)

######more coverage plots per tissue/technology per region aswell ####


# Cap coverage
pb_cov <- pmin(mcols(pb.gr)$coverage, 150)

WGBS_tail_cov  <- pmin(mcols(meth_WGBS_tail)$coverage, 150)
WGBS_blood_cov <- pmin(mcols(meth_WGBS_blood)$coverage, 150)

RRBS_tail_cov  <- pmin(mcols(meth_RRBS_tail)$coverage, 150)
RRBS_blood_cov <- pmin(mcols(meth_RRBS_blood)$coverage, 150)

# Build tidy dataframe
df_cov <- data.frame(
  coverage = c(
    pb_cov,
    WGBS_tail_cov,
    WGBS_blood_cov,
    RRBS_tail_cov,
    RRBS_blood_cov
  ),
  Technology = c(
    rep("PacBio", length(pb_cov)),
    rep("WGBS", length(WGBS_tail_cov)),
    rep("WGBS", length(WGBS_blood_cov)),
    rep("RRBS", length(RRBS_tail_cov)),
    rep("RRBS", length(RRBS_blood_cov))
  ),
  Tissue = c(
    rep("Tail", length(pb_cov)),   # or "NA" if PacBio has no tissue
    rep("Tail", length(WGBS_tail_cov)),
    rep("Blood", length(WGBS_blood_cov)),
    rep("Tail", length(RRBS_tail_cov)),
    rep("Blood", length(RRBS_blood_cov))
  )
)

p_box <- ggplot(df_cov, aes(x = Technology, y = coverage, fill = Technology)) +
  geom_boxplot(outlier.alpha = FALSE) +
  facet_wrap(~Tissue) +
  theme_bw(base_size = 18) +
  labs(
    x = "Technology",
    y = "Coverage (capped at 150)",
    title = "Coverage distribution per Technology and Tissue"
  ) +
  scale_fill_brewer(palette = "Set3")

p_box

#####per region
pb_df <- data.frame(
  coverage = pmin(pb.gr$coverage, 150),
  category = pb.gr$category,
  Dataset = "PacBio"
)

wgbs_df <- data.frame(
  coverage = pmin(meth_WGBS_merged$coverage, 150),
  category = meth_WGBS_merged$category,
  Dataset = "WGBS"
)

rrbs_df <- data.frame(
  coverage = pmin(meth_RRBS_merged$coverage, 150),
  category = meth_RRBS_merged$category,
  Dataset = "RRBS"
)


meth_all <- bind_rows(
  pb_df, wgbs_df,
  rrbs_df
)
meth_all

meth_all$category <- factor(
  meth_all$category,
  levels = c(
    "All CpGs",
    "TSS",
    "Promoter",
    "Gene Body",
    "CpG Island",
    "TE",
    "Non-TE repeat",
    "Other"
  )
)

meth_all$Dataset <- factor(
  meth_all$Dataset,
  levels = c("PacBio", "WGBS", "RRBS")
)

p <- ggplot(meth_all, aes(x = category, y = coverage, fill = Dataset)) +
  geom_boxplot(outlier.alpha = FALSE) +
  facet_wrap(~ Dataset, nrow = 1) +
  scale_fill_brewer(palette = "Set3") +
  theme_bw(base_size = 20) +
  labs(
    x = "Genomic feature",
    y = "Coverage",
    title = "Coverage distribution across genomic features"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )

p

# ============================================================
# 12. Final Combined Figure
# ============================================================

label_grob <- function(panel, label, x_offset = 0.8, y_pos = 0.95, size = 30) {
  arrangeGrob(
    panel,
    left = textGrob(
      label,
      x   = unit(1, "npc") - unit(x_offset, "lines"),
      y   = unit(y_pos, "npc"),
      gp  = gpar(fontsize = size, fontface = "bold")
    )
  )
}


layout_matrix <- rbind(
  c(1, 2, 3),
  c(4, 4, 4)
)

grid.arrange(
  arrangeGrob(p1, left = textGrob("a",
                                  x = unit(1, "npc") - unit(0.5, "lines"),
                                  y = unit(.95, "npc"),
                                  gp = gpar(fontsize = 30, fontface = "bold", lineheight = 0.8))),
  arrangeGrob(p2, left = textGrob("b",
                                  x = unit(1, "npc") - unit(1.5, "lines"),
                                  y = unit(.95, "npc"),
                                  gp = gpar(fontsize = 30, fontface = "bold", lineheight = 0.8))),
  arrangeGrob(cpg_cap, left = textGrob("c",
                                       x = unit(1, "npc") - unit(1.5, "lines"),
                                       y = unit(.95, "npc"),
                                       gp = gpar(fontsize = 30, fontface = "bold", lineheight = 0.8))),
  arrangeGrob(p3, left = textGrob("d",
                                  x = unit(1, "npc") - unit(0.5, "lines"),
                                  y = unit(.95, "npc"),
                                  gp = gpar(fontsize = 30, fontface = "bold", lineheight = 0.8))),
  layout_matrix = layout_matrix
)
