#!/usr/bin/env Rscript
# Fig 3 -- the neutral+gBGC ceiling fitted to the upper quantile of the W/S stratum.
#
# Layout: two levels. Panel A full width on top; panels B and C side by side
# beneath, stretched to the same width, all three at the same height.
#
# Why A plots pi_GC-ch and not the survey total of Fig 1: the theory bounds the
# GC-changing stratum only, so the fit must be on that stratum. Panel A shows
# the GC-conserving stratum faintly behind it so the reader can see that the
# two differ by the GC-conserving share (f_ch ~ 0.76) and are not two different
# surveys.

source("analysis/theme_lewontin.R")

d  <- read_fig_data()
dc <- subset(d, has_census)
UD <- 8.212763393697676e-07          # tau = 0.99, weights log10(Nc)
curve_ws <- function(nc) 4 * nc * 1e-8 / (1 + 4 * nc * UD)

tau_tab <- read.delim("results/vgp500/v1/swdef_audit/ceiling_quantile_fit.tsv",
                      sep = "\t")

## ---------------- Panel A: the fit -------------------------------------
nc_line <- 10^seq(log10(min(dc$nc)), log10(max(dc$nc)), length.out = 400)

pA <- ggplot(dc, aes(nc, pi_ch)) +
  annotate("rect", xmin = min(dc$nc) * 0.6, xmax = max(dc$nc) * 1.8,
           ymin = CEIL_WS_LO, ymax = CEIL_WS_HI,
           fill = "#76b7b2", alpha = 0.13) +
  geom_point(aes(nc, pi_co), size = 0.8, alpha = 0.22,
             colour = "grey55", stroke = 0) +
  geom_point(aes(colour = clade), size = 1.15, alpha = 0.68, stroke = 0) +
  geom_line(data = data.frame(nc = nc_line, y = curve_ws(nc_line)),
            aes(nc, y), colour = "black", linewidth = 0.85, inherit.aes = FALSE) +
  geom_hline(yintercept = CEIL_FIT_WS, linetype = "dotted", linewidth = 0.4) +
  geom_hline(yintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = "core \u03c0 per aligned column",
       title = "A  The ceiling fitted to the upper quantile of the GC-changing stratum",
       subtitle = sprintf(paste0("dotted: fitted ceiling %.4f (u\u03b4 = %.1e)\n",
                                 "dashed: measured central value %.4f   \u00b7   ",
                                 "band: measured range [%.3f, %.3f]   \u00b7   ",
                                 "pale grey: GC-conserving stratum"),
                          CEIL_FIT_WS, UD, CEIL_WS_CENTRAL,
                          CEIL_WS_LO, CEIL_WS_HI)) +
  theme_lewontin()

## ---------------- Panel B: estimate vs quantile level -------------------
pB <- ggplot(tau_tab, aes(tau, ceiling_ws)) +
  annotate("rect", xmin = min(dc$nc) * 0.6, xmax = max(dc$nc) * 1.8,
           ymin = CEIL_WS_LO, ymax = CEIL_WS_HI,
           fill = "#76b7b2", alpha = 0.13) +
  geom_line(colour = "grey20", linewidth = 0.6) +
  geom_point(size = 1.6, shape = 21, fill = "grey20", colour = "grey20") +
  geom_hline(yintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  scale_x_continuous(breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
                     limits = c(0.47, 1.03), expand = c(0, 0)) +
  labs(x = expression(paste("quantile level ", tau, "   (1 = one-sided envelope)")),
       y = "implied W/S ceiling \u03bc/(u\u03b4)",
       title = "B  Ceiling estimate vs quantile level",
       subtitle = sprintf("dashed: measured central value %.4f", CEIL_WS_CENTRAL)) +
  theme_lewontin()

## ---------------- Panel C: where the two values sit --------------------
w <- log10(dc$nc); w <- w / sum(w)
o <- order(dc$pi_ch)
ecdf_d <- data.frame(x = dc$pi_ch[o], y = 100 * cumsum(w[o]))
pct_central <- stats::approx(ecdf_d$x, ecdf_d$y, CEIL_WS_CENTRAL)$y
pct_fit     <- stats::approx(ecdf_d$x, ecdf_d$y, CEIL_FIT_WS)$y

pC <- ggplot(ecdf_d, aes(x, y)) +
  geom_line(colour = "#3288BD", linewidth = 0.7) +
  geom_vline(xintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_vline(xintercept = CEIL_FIT_WS, linetype = "dotted", linewidth = 0.45) +
  scale_x_log10(labels = label_log()) +
  coord_cartesian(ylim = c(0, 101)) +
  labs(x = expression(paste("core ", pi[GC-ch], " (W/S stratum)")),
       y = "cumulative percent of species",
       title = "C  Where the two values sit in the survey",
       subtitle = sprintf("central at p%.0f   \u00b7   fitted ceiling at p%.1f",
                          pct_central, pct_fit)) +
  theme_lewontin()

## ---------------- compose: A over (B | C) ------------------------------
fig <- (pA / (pB | pC)) +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.key.width = unit(4, "mm"),
        legend.spacing.x = unit(1.5, "mm"))

save_fig(fig, "results/vgp500/v1/figs/fig03_ceiling_quantile_fit.pdf",
         width_mm = 180, height_mm = 150)

cat(sprintf("wrote fig03 (vector). tau=0.99 fit: u_delta=%.3e, ceiling_ws=%.5f\n",
            UD, CEIL_FIT_WS))
cat(sprintf("  central %.4f at p%.1f ; fitted %.4f at p%.1f\n",
            CEIL_WS_CENTRAL, pct_central, CEIL_FIT_WS, pct_fit))
