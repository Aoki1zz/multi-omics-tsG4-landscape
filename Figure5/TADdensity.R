#!/usr/bin/env Rscript
library(ggplot2)
library(dplyr)
library(rtracklayer)
library(GenomicRanges)

# --- locate script dir (works with Rscript / source / RStudio) ---
script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", m))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
})

TAD_FILE <- "/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/tissue_ver3/3Dgenome/ENCFF173VDJ_K562_TAD.bed"

PEAK_DIR <- file.path(script_dir, "K562_G4peak")
if (!dir.exists(PEAK_DIR))
  stop("PEAK_DIR not found: ", PEAK_DIR,
       "\ngetwd()=", getwd(),
       "\nscript_dir=", script_dir)

PEAK_FILES <- file.path(PEAK_DIR, c(
  "blood_specific_G4.bed",
  "blood_absent_G4.bed",
  "conservedG4_0.7_clean.bed",
  "occupancy_score_final_OC2_clean.txt"
))
LABELS <- c("Specific G4", "Absent G4", "Conserved G4", "All G4")

OUT_PDF <- file.path(script_dir, "TAD_density_plot.pdf")
OUT_PNG <- file.path(script_dir, "TAD_density_plot.png")

G4_COLORS <- c(
  "Specific G4" = "#D55E00",
  "Absent G4" = "#999999",
  "Conserved G4" = "#0072B2",
  "All G4" = "#6A3D9A"
)

# TADs
tad_df <- read.table(TAD_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[, 1:3]
colnames(tad_df) <- c("chrom", "start", "end")
tad_df <- tad_df %>% filter(!is.na(chrom), !is.na(start), !is.na(end), end > start)
cat("TADs:", nrow(tad_df), "\n")

# bins: index -5..14, TAD = 0..9 (10 bins), upstream 5, downstream 5
gen_bins <- function(tads) {
  idx <- -5:14
  out <- vector("list", nrow(tads))
  for (i in seq_len(nrow(tads))) {
    bl <- (tads$end[i] - tads$start[i]) / 10
    raw_s <- tads$start[i] + idx * bl
    raw_e <- raw_s + bl
    s <- floor(raw_s)
    e <- ceiling(raw_e)
    s[s < 1] <- 1
    bad <- e <= s
    e[bad] <- s[bad] + 1
    out[[i]] <- data.frame(tad_id = i, chrom = tads$chrom[i],
                           start = s, end = e, bin_index = idx,
                           stringsAsFactors = FALSE)
  }
  bind_rows(out)
}

bins_df <- gen_bins(tad_df)
cat("bins:", nrow(bins_df), "\n")

bins_gr <- GRanges(seqnames = bins_df$chrom,
                   ranges = IRanges(bins_df$start, bins_df$end))
mcols(bins_gr)$tad_id <- bins_df$tad_id
mcols(bins_gr)$bin_index <- bins_df$bin_index

# G4 peaks (BED -> 1-based GRanges)
read_peaks <- function(f) {
  cat("reading:", basename(f), "\n")
  p <- read.table(f, header = FALSE, sep = "", stringsAsFactors = FALSE)
  if (ncol(p) < 3) stop("need >=3 cols: ", f)
  p <- p[, 1:3]
  colnames(p) <- c("chrom", "start", "end")
  p <- p %>% filter(!is.na(chrom), !is.na(start), !is.na(end),
                    grepl("^chr", chrom), start >= 0, end > start)
  GRanges(seqnames = p$chrom, ranges = IRanges(p$start + 1, p$end))
}

# per-bin mean peak count, normalized by total peaks per G4 type
res_list <- list()
for (i in seq_along(PEAK_FILES)) {
  lab <- LABELS[i]
  gr <- read_peaks(PEAK_FILES[i])
  total <- length(gr)
  cat(lab, "peaks:", total, "\n")
  if (total == 0) { warning("no peaks: ", lab); next }

  cnt <- countOverlaps(bins_gr, gr, ignore.strand = TRUE)
  m <- data.frame(tad_id = mcols(bins_gr)$tad_id,
                  bin_index = mcols(bins_gr)$bin_index,
                  peak_count = cnt) %>%
    group_by(bin_index) %>%
    summarise(mean_peak_count = mean(peak_count, na.rm = TRUE), .groups = "drop") %>%
    mutate(relative_peak_count = mean_peak_count / total, G4 = lab)
  res_list[[lab]] <- m
}

plot_data <- bind_rows(res_list)
plot_data$G4 <- factor(plot_data$G4,
  levels = c("Specific G4", "Absent G4", "Conserved G4", "All G4"))

# auto y range, ~8% margin
y_min <- min(plot_data$relative_peak_count, na.rm = TRUE)
y_max <- max(plot_data$relative_peak_count, na.rm = TRUE)
cat("y range:", y_min, "~", y_max, "\n")
y_rng <- y_max - y_min
if (y_rng == 0) y_rng <- abs(y_max)
y_lo <- max(0, y_min - y_rng * 0.08)
y_hi <- y_max + y_rng * 0.08
if (y_hi <= 0) y_hi <- 0.001
cat("plot y:", y_lo, "~", y_hi, "\n")

p <- ggplot(plot_data, aes(bin_index, relative_peak_count, color = G4, group = G4)) +
  annotate("rect", xmin = -0.5, xmax = 9.5, ymin = -Inf, ymax = Inf,
           fill = "grey95", alpha = 0.6) +
  geom_vline(xintercept = c(-0.5, 9.5), linetype = "dashed",
             linewidth = 0.5, color = "grey60") +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = G4_COLORS,
    breaks = c("Specific G4", "Absent G4", "Conserved G4", "All G4")) +
  scale_x_continuous(breaks = c(-5, 0, 5, 9, 14),
    labels = c("-5", "0", "5", "9", "14"),
    limits = c(-5, 14),
    expand = expansion(mult = c(0, 0)),
    minor_breaks = NULL) +
  scale_y_continuous(limits = c(y_lo, y_hi), n.breaks = 5,
    expand = expansion(mult = c(0, 0))) +
  labs(x = "Relative position to TAD", y = "Relative Peak Count", color = NULL) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(
    axis.title = element_text(size = 12, family = "Arial"),
    axis.text = element_text(size = 10, family = "Arial", color = "black"),
    legend.text = element_text(size = 9, family = "Arial"),
    legend.position = "right",
    legend.key = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
    axis.line = element_blank(),
    axis.ticks = element_line(colour = "black", linewidth = 0.6),
    panel.grid = element_blank(),
    legend.key.size = unit(0.45, "cm"),
    legend.spacing.y = unit(0.1, "cm")
  )

ggsave(OUT_PDF, p, width = 7, height = 5, units = "in", device = cairo_pdf)
ggsave(OUT_PNG, p, width = 7, height = 5, units = "in", dpi = 600)
print(p)
cat("\ndone. pdf:", OUT_PDF, "\npng:", OUT_PNG, "\n")