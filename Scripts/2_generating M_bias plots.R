####M-bias Combined Plot####

library(ggplot2)
library(data.table)
library(dplyr)
library(gridExtra)
library(stringr)

# M-bias directories
WGBS_tail_dir  <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/WGBS cov.gz/M_bias"
"H41-F324_pe.deduplicated.M-bias.txt"
"H41-F324_pe.deduplicated.bismark.cov.gz"
WGBS_blood_dir <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/subset (parents)/M_bias"
"F56_pe.deduplicated.M-bias.txt"
"F56_pe.deduplicated.bismark.cov.gz"
RRBS_blood_dir_1 <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz/M_bias"
"Sample_XD-3970-Sample-A1_pe.sam.M-bias.gz"
"Sample_XD-3970-Sample-A1_pe.sam.bismark.cov.gz"
RRBS_blood_dir_2 <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz 2025/M_bias" 
"Sample_YH-4392-Sample-A1_pe.sam.M-bias.txt"
"Sample_YH-4392-Sample-A1_pe.sam.bismark.cov.gz"
RRBS_tail_dir  <- "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/RRBS cov.gz 2025/M_bias"
"Sample_YH-4392-Sample-A6_pe.sam.M-bias.txt"
"Sample_YH-4392-Sample-A6_pe.sam.bismark.cov.gz"

# ── Reader: parses one M-bias .txt file into a long data.frame ────────────────
read_mbias <- function(filepath, sample_name) {
  lines <- readLines(filepath)
  
  # Find lines like "CpG context (R1)", "CHG context (R2)" etc.
  context_idx    <- grep("^(CpG|CHG|CHH) context", lines)
  context_labels <- sub(" context.*", "", lines[context_idx])        # "CpG","CHG","CHH"
  read_labels    <- str_extract(lines[context_idx], "R[12]")         # "R1","R2"
  
  results <- vector("list", length(context_idx))
  
  for (i in seq_along(context_idx)) {
    # Data starts 3 lines after the context header (header, ====, col names)
    start <- context_idx[i] + 3
    end   <- if (i < length(context_idx)) context_idx[i + 1] - 1 else length(lines)
    
    block <- lines[start:end]
    block <- block[nzchar(trimws(block))]
    if (length(block) == 0) next
    
    df <- tryCatch(
      read.table(text = block, header = FALSE, sep = "\t",
                 col.names = c("position", "count_M", "count_U", "pct_meth", "coverage")),
      error = function(e) { message("Parse error in ", sample_name, " block ", i); NULL }
    )
    if (is.null(df)) next
    
    df$context <- context_labels[i]
    df$read    <- read_labels[i]
    df$sample  <- sample_name
    results[[i]] <- df
  }
  rbindlist(results, fill = TRUE)
}

# ── Step 1: Rebuild sample lists exactly as your main script does ──────────────

# WGBS_tail (n=15) ----
wgbs_tail_cov_files <- list.files(
  "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/WGBS cov.gz",
  pattern = "\\.cov\\.gz$", full.names = FALSE)
wgbs_tail_samples <- gsub("\\.deduplicated\\.bismark\\.cov\\.gz", "", wgbs_tail_cov_files)
wgbs_tail_samples <- gsub("_pe$", "", wgbs_tail_samples)

# WGBS_blood (n=5) ----
wgbs_blood_cov_files <- list.files(
  "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/subset (parents)",
  pattern = "\\.cov\\.gz$", full.names = FALSE)
wgbs_blood_samples <- gsub("\\.deduplicated\\.bismark\\.cov\\.gz", "", wgbs_blood_cov_files)
wgbs_blood_samples <- gsub("_pe$", "", wgbs_blood_samples)

# RRBS_blood (n=81) — two dirs merged ----
rrbs_blood_cov_files <- c(
  list.files("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz",
             pattern = "\\.bismark\\.cov\\.gz$", full.names = FALSE),
  list.files("C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/RRBS immune 2023/DMseq/cov.gz 2025",
             pattern = "\\.bismark\\.cov\\.gz$", full.names = FALSE)
)
rrbs_blood_samples <- gsub("_pe\\.sam\\.bismark\\.cov\\.gz", "", rrbs_blood_cov_files)

# RRBS_tail (n=7) ----
rrbs_tail_cov_files <- list.files(
  "C:/Users/joshu381/OneDrive - Uppsala universitet/Documents/PhD/UPPMAX/WGBS temp exp/scripts/R_scripts_DMRs/Rscripts_genetic/RRBS cov.gz 2025",
  pattern = "\\.bismark\\.cov\\.gz$", full.names = FALSE)
rrbs_tail_samples <- gsub("_pe\\.sam\\.bismark\\.cov\\.gz", "", rrbs_tail_cov_files)

# ── Step 2: Load M-bias files, filtered to matched samples ────────────────────

load_mbias_dir <- function(dir, strip_pattern, keep_samples) {
  files <- list.files(dir, pattern = "M-bias", full.names = TRUE)
  # derive sample name from M-bias filename using the matching strip pattern
  names_from_mbias <- gsub(strip_pattern, "", basename(files))
  keep <- names_from_mbias %in% keep_samples
  message(sum(keep), " / ", length(files), " M-bias files matched in: ", dir)
  if (sum(keep) == 0) return(NULL)
  rbindlist(
    mapply(read_mbias,
           filepath    = files[keep],
           sample_name = names_from_mbias[keep],
           SIMPLIFY    = FALSE),
    fill = TRUE
  )
}

# Each strip_pattern converts the M-bias filename → sample name,
# which must match exactly what the cov.gz strip produces above
# Diagnostic: compare what M-bias names resolve to vs your sample list
files <- list.files(WGBS_tail_dir, pattern = "M-bias", full.names = FALSE)
data.frame(
  file        = files,
  parsed_name = gsub("\\.deduplicated\\.M-bias\\.txt$", "", files),
  in_samples  = gsub("\\.deduplicated\\.M-bias\\.txt$", "", files) %in% wgbs_tail_samples
)

print(wgbs_tail_samples)
mbias_wgbs_tail <- load_mbias_dir(
  dir           = WGBS_tail_dir,
  strip_pattern = "_pe\\.deduplicated\\.M-bias\\.txt$",  # removes "_pe.deduplicated.M-bias.txt"
  keep_samples  = wgbs_tail_samples
)
length(unique(mbias_wgbs_tail$sample))

mbias_wgbs_blood <- load_mbias_dir(
  dir           = WGBS_blood_dir,
  strip_pattern = "_pe\\.deduplicated\\.M-bias\\.txt$",
  keep_samples  = wgbs_blood_samples
)
length(unique(mbias_wgbs_blood$sample))

files <- list.files(RRBS_blood_dir_1, pattern = "M-bias", full.names = FALSE)
data.frame(
  file        = files,
  parsed_name = gsub("_pe\\.sam\\.M-bias\\.gz$", "", files),
  in_samples  = gsub("_pe\\.sam\\.M-bias\\.gz$", "", files) %in% rrbs_blood_samples
)
print(head(rrbs_blood_samples, 10))

# dir_2
files <- list.files(RRBS_blood_dir_2, pattern = "M-bias", full.names = FALSE)
data.frame(
  parsed_name = gsub("_pe\\.sam\\.M-bias\\.txt$", "", files),
  in_samples  = gsub("_pe\\.sam\\.M-bias\\.txt$", "", files) %in% rrbs_blood_samples
)

# RRBS_tail
files <- list.files(RRBS_tail_dir, pattern = "M-bias", full.names = FALSE)
data.frame(
  parsed_name = gsub("_pe\\.sam\\.M-bias\\.txt$", "", files),
  in_samples  = gsub("_pe\\.sam\\.M-bias\\.txt$", "", files) %in% rrbs_tail_samples
)

mbias_rrbs_blood_1 <- load_mbias_dir(
  dir           = RRBS_blood_dir_1,
  strip_pattern = "_pe\\.sam\\.M-bias\\.txt$",  # was .gz, all files are actually .txt
  keep_samples  = rrbs_blood_samples
)

mbias_rrbs_blood_2 <- load_mbias_dir(
  dir           = RRBS_blood_dir_2,
  strip_pattern = "_pe\\.sam\\.M-bias\\.txt$",         # "Sample_YH-..._pe.sam.M-bias.txt" → "Sample_YH-..."
  keep_samples  = rrbs_blood_samples
)
mbias_rrbs_blood <- rbindlist(list(mbias_rrbs_blood_1, mbias_rrbs_blood_2), fill = TRUE)
length(unique(mbias_rrbs_blood$sample))

mbias_rrbs_tail  <- load_mbias_dir(
  dir           = RRBS_tail_dir,
  strip_pattern = "_pe\\.sam\\.M-bias\\.txt$",         # "Sample_YH-..._pe.sam.M-bias.txt" → "Sample_YH-..."
  keep_samples  = rrbs_tail_samples
)
length(unique(mbias_rrbs_tail$sample))
# ── Step 3: Quick check — should match your n's ───────────────────────────────
cat("WGBS tail samples in M-bias data: ",  length(unique(mbias_wgbs_tail$sample)),  "\n")
cat("WGBS blood samples in M-bias data: ", length(unique(mbias_wgbs_blood$sample)), "\n")
cat("RRBS blood samples in M-bias data: ", length(unique(mbias_rrbs_blood$sample)), "\n")
cat("RRBS tail samples in M-bias data: ",  length(unique(mbias_rrbs_tail$sample)),  "\n")

library(ggplot2)
library(data.table)
library(cowplot)

# Bismark-matching colours
ctx_colours <- c(CpG = "#1a1a2e", CHG = "#e07b00", CHH = "#00897b")

plot_mbias <- function(dat, title_label) {
  
  sm <- dat[, .(
    mean_meth  = mean(pct_meth,  na.rm = TRUE),
    sd_meth    = sd(pct_meth,    na.rm = TRUE),
    mean_calls = mean(coverage,  na.rm = TRUE)
  ), by = .(position, context, read)]
  
  sm[, `:=`(
    lower = pmax(mean_meth - sd_meth, 0),
    upper = pmin(mean_meth + sd_meth, 100)
  )]
  
  max_calls    <- max(sm$mean_calls, na.rm = TRUE)
  scale_factor <- 100 / max_calls
  
  make_panel <- function(read_label) {
    d <- sm[read == read_label]
    
    ggplot(d, aes(x = position, colour = context, fill = context)) +
      # Coverage shaded area — use ribbon from 0 to scaled value
      geom_ribbon(aes(ymin = 0, ymax = mean_calls * scale_factor),
                  alpha = 0.2, colour = NA) +
      # SD ribbon for % methylation
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  alpha = 0.15, colour = NA) +
      # % methylation line
      geom_line(aes(y = mean_meth), linewidth = 1.2) +
      scale_colour_manual(
        values = ctx_colours,
        labels = c(CpG = "CpG methylation",
                   CHG = "CHG methylation",
                   CHH = "CHH methylation")
      ) +
      scale_fill_manual(
        values = ctx_colours,
        labels = c(CpG = "CpG total calls",
                   CHG = "CHG total calls",
                   CHH = "CHH total calls")
      ) +
      scale_y_continuous(
        name     = "% Methylation",
        limits   = c(0, 100),
        breaks   = seq(0, 100, 25),
        labels   = function(x) paste0(x, "%"),
        sec.axis = sec_axis(
          transform = ~ . / scale_factor,
          name      = "# Methylation Calls",
          labels    = function(x) {
            ifelse(x >= 1e6, paste0(round(x/1e6, 1), "M"),
                   ifelse(x >= 1e3, paste0(round(x/1e3,  0), "K"), x))
          }
        )
      ) +
      labs(
        title  = paste(title_label, "-", read_label),
        x      = "Position in Read [bp]",
        colour = NULL,
        fill   = NULL
      ) +
      guides(
        colour = guide_legend(order = 1, override.aes = list(linewidth = 1.5, fill = NA)),
        fill   = guide_legend(order = 2, override.aes = list(alpha = 0.2,     colour = NA))
      ) +
      theme_bw(base_size = 18) +
      theme(
        panel.grid.minor   = element_blank(),
        plot.title         = element_text(face = "bold", size = 15, hjust = 0.5),
        axis.title.y.right = element_text(colour = "grey40"),
        axis.text.y.right  = element_text(colour = "grey40"),
        legend.position    = "right",
        legend.key.size    = unit(0.8, "lines"),
        legend.text        = element_text(size = 18),
        plot.margin        = margin(4, 6, 4, 6)
      )
  }
  
  list(R1 = make_panel("R1"),
       R2 = make_panel("R2"))
}

# ── Generate ──────────────────────────────────────────────────────────────────
panels_wgbs_tail  <- plot_mbias(mbias_wgbs_tail,  "WGBS tail (n=15)")
panels_wgbs_blood <- plot_mbias(mbias_wgbs_blood, "WGBS blood (n=5)")
panels_rrbs_blood <- plot_mbias(mbias_rrbs_blood, "RRBS blood (n=81)")
panels_rrbs_tail  <- plot_mbias(mbias_rrbs_tail,  "RRBS tail (n=7)")

# ── Assemble ──────────────────────────────────────────────────────────────────
final_plot <- plot_grid(
  panels_wgbs_tail$R1,  panels_wgbs_tail$R2,
  panels_wgbs_blood$R1, panels_wgbs_blood$R2,
  panels_rrbs_blood$R1, panels_rrbs_blood$R2,
  panels_rrbs_tail$R1,  panels_rrbs_tail$R2,
  ncol       = 2,
  align      = "hv",
  axis       = "tblr",
  labels     = c("a","","b","","c","","d",""),
  label_size = 20
)

final_plot

