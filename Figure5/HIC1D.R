#!/usr/bin/env Rscript
library(ggplot2)
library(dplyr)

BASE <- paste0("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/",
               "tissue_ver3/Figures_Adobe/Figure5/APA")
LABELS <- c("Specific G4", "Absent G4", "Conserved G4", "All G4")
COLORS <- c("Specific G4" = "#D55E00", "Absent G4" = "#999999",
            "Conserved G4" = "#0072B2", "All G4" = "#6A3D9A")
X_MIN <- -50; X_MAX <- 50
Y_MIN <- -0.2; Y_MAX <- 0.4

read_g4 <- function(files, labels) {
  dl <- lapply(seq_along(files), function(i) {
    df <- read.table(files[i], header = FALSE, sep = "", stringsAsFactors = FALSE)
    if (ncol(df) < 2) stop("need >=2 cols: ", files[i])
    df <- df[, 1:2]
    names(df) <- c("distance", "signal")
    df$distance <- as.numeric(df$distance) / 1000
    df$signal <- as.numeric(df$signal)
    df$G4 <- labels[i]
    df
  })
  d <- bind_rows(dl)
  d$G4 <- factor(d$G4, levels = labels)
  d
}

plot_g4 <- function(d, ylab, clip) {
  p <- ggplot(d, aes(distance, signal, color = G4)) +
    geom_line(linewidth = 1.2, na.rm = TRUE) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "grey60") +
    geom_hline(yintercept = 0, linewidth = 0.5, color = "grey60") +
    scale_color_manual(values = COLORS) +
    labs(x = "Distance (kb)", y = ylab, color = NULL) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      axis.title = element_text(size = 12, family = "Arial"),
      axis.text = element_text(size = 10, family = "Arial"),
      legend.text = element_text(size = 9, family = "Arial"),
      legend.position = "right",
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.6),
      panel.grid = element_blank()
    )
  if (clip == "coord") {
    p + scale_x_continuous(breaks = seq(X_MIN, X_MAX, 10),
                           expand = expansion(mult = c(0, 0))) +
      scale_y_continuous(breaks = seq(Y_MIN, Y_MAX, 0.1),
                         expand = expansion(mult = c(0.01, 0.02))) +
      coord_cartesian(xlim = c(X_MIN, X_MAX), ylim = c(Y_MIN, Y_MAX), expand = FALSE)
  } else {
    p + scale_x_continuous(breaks = seq(X_MIN, X_MAX, 10),
                           limits = c(X_MIN, X_MAX),
                           expand = expansion(mult = c(0, 0))) +
      scale_y_continuous(limits = c(Y_MIN, Y_MAX),
                         breaks = seq(Y_MIN, Y_MAX, 0.1),
                         expand = expansion(mult = c(0.01, 0.02)))
  }
}

run_one <- function(files, ylab, out_prefix, clip) {
  miss <- files[!file.exists(files)]
  if (length(miss)) stop("missing files:\n", paste(miss, collapse = "\n"))
  d <- read_g4(files, LABELS)
  cat("\n", out_prefix, ": ", nrow(d), " rows\n", sep = "")
  cat("y range:", paste(signif(range(d$signal, na.rm = TRUE), 4), collapse = " to "), "\n")
  p <- plot_g4(d, ylab, clip)
  ggsave(paste0(out_prefix, ".pdf"), p, width = 7, height = 5,
         units = "in", device = cairo_pdf)
  ggsave(paste0(out_prefix, ".png"), p, width = 7, height = 5,
         units = "in", dpi = 600)
  print(p)
}

run_one(
  c(paste0(BASE, "/APA_SpecificG4_DLR/blood_specific_G4_SpecificG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_DLR/blood_absent_G4_AbsentG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_DLR/conservedG4_0.7_clean_ConservedG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_DLR/occupancy_score_final_OC2_clean.txt_AllG4_agg.txt")),
  "Median DLR Score", "G4_aggregation_DLR", "coord"
)

run_one(
  c(paste0(BASE, "/APA_SpecificG4_IS/blood_specific_G4_SpecificG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_IS/blood_absent_G4_AbsentG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_IS/conservedG4_0.7_clean_ConservedG4_agg.txt"),
    paste0(BASE, "/APA_SpecificG4_IS/occupancy_score_final_OC2_clean.txt_AllG4_agg.txt")),
  "Median IS Score", "G4_aggregation_IS", "scale"
)