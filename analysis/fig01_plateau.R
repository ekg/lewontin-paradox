#!/usr/bin/env Rscript
# Fig 1 -- Lewontin's Plateau, on ordinary (total) core heterozygosity.
#
# One figure, three panels, two levels:
#   A (full width, top)     observation: total core pi vs actual census size
#   B (below, left)         the one-parameter ceiling fit against quantile level
#   C (below, right)        the cumulative distribution, with the measured
#                           central value, the upper-quantile fit, and the
#                           empirical limit marked
#
# Everything is on total pi, the quantity the survey and Lewontin's paradox are
# both about. The GC-changing share f_ch enters only once -- converting the
# measured W/S-stratum central value to its total-pi equivalent; the fit itself
# is on total pi and needs no conversion. Vector output at 180 mm / 8 pt.

source("analysis/theme_lewontin.R")

d   <- read_fig_data()
dc  <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
L   <- 0.0165
CEIL_CENTRAL_WS <- 0.0071
CEIL_LO_WS <- 0.004; CEIL_HI_WS <- 0.018

fch      <- dc$pi_ch / dc$pi_total
fch_med  <- median(fch, na.rm = TRUE)
fch_q    <- quantile(fch, c(.25, .75), na.rm = TRUE)
th_central <- CEIL_CENTRAL_WS / fch_med
th_lo      <- CEIL_LO_WS / fch_med
th_hi      <- CEIL_HI_WS / fch_med

UD   <- 10^seq(-13.5, -3, length.out = 30000)
fit_ceiling <- function(tau) {
  f <- 4 * dc$nc %o% rep(1, length(UD)) * 1e-8 /
       (1 + 4 * dc$nc %o% UD)
  y <- dc$pi_total
  w <- log10(dc$nc); w <- w / sum(w)
  res <- y - f
  loss <- colSums(w * pmax(tau * res, (tau - 1) * res))
  ud <- UD[which.min(loss)]
  c(u_delta = ud, A = 1e-8 / ud)
}
tau_tab <- data.frame(tau = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
tau_tab <- cbind(tau_tab, t(vapply(tau_tab$tau, fit_ceiling,
                                   c(u_delta = 0, A = 0))))
fit <- fit_ceiling(0.99)
A <- unname(fit["A"])
write.table(tau_tab, "results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

## ---- A: observation + fit together --------------------------------------
xl <- 10^seq(log10(min(dc$nc)), log10(max(dc$nc)), length.out = 500)
curve_d <- data.frame(nc = xl, y = 4 * xl * 1e-8 / (1 + 4 * xl * fit["u_delta"]))
lbl <- dc[dc$species_short %in% c("Spea bombifrons", "Electrona antarctica"), ]

pa <- ggplot(dc, aes(nc, pi_total)) +
  annotate("rect", xmin = min(dc$nc) * 0.6, xmax = max(dc$nc) * 1.8,
           ymin = th_lo, ymax = th_hi, fill = "#76b7b2", alpha = 0.14) +
  geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.5,
             colour = "grey25") +
  geom_point(aes(colour = clade), size = 1.15, alpha = 0.62, stroke = 0) +
  geom_line(data = curve_d, aes(nc, y), colour = "black", linewidth = 0.9,
            inherit.aes = FALSE) +
  geom_hline(yintercept = th_central, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_text(data = lbl, aes(label = species_short,
                            hjust = ifelse(grepl("Electrona", species_short), 1.12, -0.1)),
            vjust = -0.9, size = 2.4, colour = "grey15", show.legend = FALSE) +
  scale_x_log10(labels = label_log(), expand = expansion(mult = c(0.03, 0.16))) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("core heterozygosity ", pi)),
       title = "A  Lewontin's Plateau: observation and upper-quantile fit",
       subtitle = sprintf(paste0("n = %d species   \u00b7   dashed: empirical limit %.4f   ",
                                 "\u00b7   line: fitted ceiling %.4f\n",
                                 "band: measured-parameter prediction [%.3f, %.3f]   ",
                                 "\u00b7   green dashed: its central value"),
                          nrow(dc), L, A, th_lo, th_hi)) +
  theme_lewontin()

## ---- B: tau sweep -------------------------------------------------------
pb <- ggplot(tau_tab, aes(tau, A)) +
  annotate("rect", xmin = 0.47, xmax = 1.03,
           ymin = th_lo, ymax = th_hi, fill = "#76b7b2", alpha = 0.13) +
  geom_line(colour = "grey20", linewidth = 0.6) +
  geom_point(size = 1.5, shape = 21, fill = "grey20", colour = "grey20") +
  geom_hline(yintercept = th_central, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_vline(xintercept = 0.99, linetype = "dotted", linewidth = 0.4) +
  scale_x_continuous(breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
                     limits = c(0.47, 1.03), expand = c(0, 0)) +
  labs(x = expression(paste("quantile level ", tau)),
       y = "fitted ceiling (total core ", pi, ")",
       title = "B  Ceiling estimate vs the quantile fitted",
       subtitle = "the median understates a bound; the upper tail converges") +
  theme_lewontin()

## ---- C: cumulative distribution ----------------------------------------
o <- order(dc$pi_total)
ecdf_d <- data.frame(x = dc$pi_total[o],
                     y = 100 * seq_len(nrow(dc)) / nrow(dc))
pct <- function(val) 100 * mean(dc$pi_total <= val)
pc <- ggplot(ecdf_d, aes(x, y)) +
  geom_line(colour = "#3288BD", linewidth = 0.7) +
  geom_vline(xintercept = th_central, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_vline(xintercept = A, linetype = "dotted", linewidth = 0.45) +
  geom_vline(xintercept = L, linetype = "dashed", linewidth = 0.45) +
  scale_x_log10(labels = label_log()) +
  coord_cartesian(ylim = c(0, 101)) +
  labs(x = expression(paste("core heterozygosity ", pi)),
       y = "cumulative percent of species",
       title = "C  Where the limit and the fit sit",
       subtitle = sprintf("measured prediction at p%.0f   \u00b7   fitted ceiling at p%.1f",
                          pct(th_central), pct(A))) +
  theme_lewontin()

fig <- (pa / (pb | pc)) + plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.spacing.x = unit(1.5, "mm"))

save_fig(fig, "results/vgp500/v1/figs/fig01_plateau.pdf", width_mm = 180,
         height_mm = 175)
cat(sprintf("wrote fig01_plateau (3 panels, vector): f_ch median %.3f; fitted A %.4f (%.2f L); measured total central %.4f\n",
            fch_med, A, A / L, th_central))
