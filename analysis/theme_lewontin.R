# Shared figure foundation for the Lewontin's Plateau manuscript.
#
# Every figure in the paper is produced through this file so that three things
# cannot drift apart between figures:
#
#   1. CLADE COLOURS. One assignment, fixed here, used everywhere. Colors are
#      drawn from the ColorBrewer Spectral / RdYlBu / PuOr families with the
#      washed-out middle of Spectral replaced (its two palest entries are
#      unreadable as small points on white). Fish are blue, mammals red, birds
#      orange, reptiles green-teal, amphibians purple, everything else grey --
#      the same in every panel of every figure.
#
#   2. SIZE AND TYPE. All figures are emitted as VECTOR PDF at a fixed physical
#      width (180 mm, i.e. a full page width in a two-column journal) with an
#      8 pt base size, so that after the publisher's reduction every glyph is
#      at final rendering size rather than shrunk into illegibility.
#
#   3. LEGENDS. One legend per figure, collected across panels. Panel-level
#      legends that repeat the same colour key are switched off; the
#      instruction is a shared legend, or a direct label, never a repeat.
#
# Usage:
#   source("analysis/theme_lewontin.R")
#   p <- ggplot(...) + clade_scale + theme_lewontin()
#   save_fig(p, "results/vgp500/v1/figs/figXX_name.pdf", height_mm = 95)
#
# Data: every script reads results/vgp500/v1/swdef_audit/figure_data_species.tsv,
# produced by analysis/export_figure_data.py, so no two figures can disagree
# about a species' value.

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(scales); library(dplyr)
})

FIG_DATA <- "results/vgp500/v1/swdef_audit/figure_data_species.tsv"

## ---- the single clade palette (ColorBrewer families, high chroma) --------
CLADE_COL <- c(
  "Fish"       = "#3288BD",  # Spectral blue
  "Mammals"    = "#D53E4F",  # Spectral red
  "Birds"      = "#FDAE61",  # Spectral orange
  "Reptiles"   = "#66C2A5",  # Spectral green-teal
  "Amphibians" = "#5E4FA2",  # PuOr purple
  "Other"      = "#9E9E9E"
)
CLADE_ORDER <- c("Fish", "Mammals", "Birds", "Reptiles", "Amphibians", "Other")

## reference levels used repeatedly in the text
CEIL_WS_CENTRAL <- 0.0071    # measured-parameter W/S central, mu_SW = 1e-8
CEIL_WS_LO      <- 0.004
CEIL_WS_HI      <- 0.018
CEIL_FIT_WS     <- 0.012176  # quantile fit at tau = 0.99
# ---- f_ch convention (reviewer catch 2026-12-12): TWO DIFFERENT QUANTITIES ----
# F_CH_CENTRAL: the DIVERSITY SHARE pi_ch/pi_total, median 0.8347 (IQR
#   0.8156-0.8481) among the 275 census species (0.8206 over all 458).
#   This is the CENTRAL conversion: total equivalent = W/S / 0.835.
#   (The old F_CH = 0.76 was the composition-null SUBSTITUTION fraction,
#   median f_gc_changing -- a different quantity; do not use it for
#   diversity-share conversions.)
# F_CH_FRONTIER_CONSERVATIVE: declared conservative constant 0.75 for
#   total ENVELOPE statements at the frontier (a single median share is
#   not a bound: Spea 0.7706, Electrona 0.7469, Peromyscus 0.8386).
#   Say it is conservative, or convert species-specifically.
F_CH_CENTRAL                 <- 0.8347
F_CH_FRONTIER_CONSERVATIVE   <- 0.75

## ---- theme --------------------------------------------------------------
theme_lewontin <- function(base_size = 8, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(colour = "grey92", linewidth = 0.25),
      panel.border       = element_rect(colour = "grey30", linewidth = 0.4),
      axis.ticks         = element_line(colour = "grey30", linewidth = 0.3),
      axis.text          = element_text(colour = "grey20", size = base_size - 1),
      axis.title         = element_text(size = base_size),
      plot.title         = element_text(size = base_size + 0.5, face = "plain",
                                        hjust = 0, margin = margin(b = 3)),
      plot.subtitle      = element_text(size = base_size - 1, colour = "grey35",
                                        hjust = 0, margin = margin(b = 4)),
      plot.tag           = element_text(size = base_size + 1, face = "bold"),
      legend.title       = element_blank(),
      legend.text        = element_text(size = base_size - 1),
      legend.key.size    = unit(3.2, "mm"),
      legend.background  = element_blank(),
      legend.key         = element_blank(),
      legend.margin      = margin(0, 0, 0, 0),
      plot.margin        = margin(3, 5, 3, 3)
    )
}

## clade colour + shape scale, one legend
clade_scale <- scale_colour_manual(values = CLADE_COL, breaks = CLADE_ORDER,
                                   name = NULL, drop = TRUE)
clade_fill  <- scale_fill_manual(values = CLADE_COL, breaks = CLADE_ORDER,
                                 name = NULL, drop = TRUE)

## ---- vector output at a fixed physical width ----------------------------
save_fig <- function(plot, file, width_mm = 180, height_mm = 95, dpi = 600) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  ggsave(file, plot = plot,
         width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", device = grDevices::cairo_pdf, limitsize = FALSE)
  # a raster preview for quick inspection only; never used in the manuscript
  png_file <- sub("\\.pdf$", ".png", file)
  ggsave(png_file, plot = plot,
         width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
  invisible(file)
}

## ---- helpers ------------------------------------------------------------
read_fig_data <- function() {
  d <- read.delim(FIG_DATA, sep = "\t", stringsAsFactors = FALSE)
  d$clade      <- factor(d$clade, levels = CLADE_ORDER)
  d$has_census <- as.logical(d$has_census)
  d$has_mass   <- as.logical(d$has_mass)
  d$flag       <- as.integer(d$flag)
  d
}

fmt_log10 <- function(x) label_log10(x)
