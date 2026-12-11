#!/usr/bin/env Rscript
# Fig 1 -- Lewontin's Plateau, on ordinary (total) core heterozygosity.
#
# One quantity throughout: total core pi against actual census size. Panel A is
# the observation the paper starts from (points and the empirical limit). Panel B
# is the same data with the neutral+gBGC ceiling fitted to its upper quantile.
#
# The fit is on TOTAL pi, so nothing needs converting for the fit itself. The
# fitted asymptote A = mu/(u*delta) on this axis absorbs the GC-conserving
# stratum and is therefore the TOTAL-pi ceiling, not the gBGC coefficient; u*delta
# is not reported from this fit (it is derived from the GC-changing stratum
# separately). The theory's own prediction is shown by converting its W/S value
# mu_SW/(u*delta) to the total-pi scale with the observed GC-changing share
# f_ch (median and IQR from the survey), which is the only place f_ch enters.

source("analysis/theme_lewontin.R")

d   <- read_fig_data()
dc  <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
nc  <- as.numeric(dc$nc)
y   <- as.numeric(dc$pi_total)
w   <- log10(nc); w <- w / sum(w)
L   <- 0.0165                       # empirical core limit (limit_fit.R)
CEIL_CENTRAL_WS <- 0.0071           # measured-parameter W/S central, mu = 1e-8
CEIL_LO_WS <- 0.004; CEIL_HI_WS <- 0.018

## GC-changing share: converts a W/S prediction to the total-pi scale
fch <- dc$pi_ch / dc$pi_total
fch_med <- median(fch, na.rm = TRUE)
fch_q   <- quantile(fch, c(.25, .75), na.rm = TRUE)
th_central <- CEIL_CENTRAL_WS / fch_med
th_lo      <- CEIL_LO_WS / fch_med
th_hi      <- CEIL_HI_WS / fch_med

## ---- one-parameter upper-quantile fit of A (and hence u*delta) ----------
UD <- 10^seq(-13.5, -3, length.out = 30000)
fit_ceiling <- function(tau) {
  f <- 1e-8 * 4 * nc %o% rep(1, length(UD)) / (1 + 4 * nc %o% UD)
  r <- y - f
  loss <- colSums(w * pmax(tau * r, (tau - 1) * r))
  ud <- UD[which.min(loss)]
  c(u_delta = ud, A = 1e-8 / ud)
}
tau_tab <- data.frame(tau = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
tau_tab <- cbind(tau_tab, t(vapply(tau_tab$tau, fit_ceiling, c(u_delta = 0, A = 0))))
fit <- fit_ceiling(0.99)
A   <- unname(fit["A"]); UDfit <- unname(fit["u_delta"])

cat(sprintf("f_ch median %.3f (IQR %.3f-%.3f)\n", fch_med, fch_q[1], fch_q[2]))
cat(sprintf("fit on total pi at tau=0.99: A = %.4f (u_delta_eff = %.2e)\n", A, UDfit))
cat(sprintf("theory on total scale: central %.4f, range [%.4f, %.4f]\n",
            th_central, th_lo, th_hi))
cat(sprintf("L = %.4f ; observed max total pi = %.4f ; A/L = %.2f ; A/central = %.2f\n",
            L, max(y), A / L, A / th_central))

lbl <- dc[dc$species_short %in% c("Spea bombifrons", "Electrona antarctica"), ]

## ---- Panel A: the observation -------------------------------------------
pA <- ggplot(dc, aes(nc, pi_total)) +
  geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = min(nc) * 0.75, y = L * 0.78, hjust = 0, size = 2.5,
           label = sprintf("empirical limit  L = %.4f", L)) +
  geom_point(aes(colour = clade), size = 1.2, alpha = 0.68, stroke = 0,
             show.legend = FALSE) +
  geom_text(data = lbl, aes(label = species_short,
                             hjust = ifelse(grepl("Electrona", species_short), 1.12, -0.1)),
            vjust = -0.9, size = 2.4, colour = "grey15", show.legend = FALSE) +
  scale_x_log10(labels = label_log(),
                expand = expansion(mult = c(0.03, 0.16))) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("core heterozygosity ", pi)),
       title = "A  The pattern: heterozygosity rises, then flattens below a limit",
       subtitle = sprintf("n = %d species with compiled census size", nrow(dc))) +
  theme_lewontin()

## ---- Panel B: the fit ---------------------------------------------------
xl <- 10^seq(log10(min(nc)), log10(max(nc)), length.out = 500)
curve_d <- data.frame(nc = xl, y = 4 * xl * 1e-8 / (1 + 4 * xl * UDfit))

pB <- ggplot(dc, aes(nc, pi_total)) +
  annotate("rect", xmin = min(nc) * 0.6, xmax = max(nc) * 1.8,
           ymin = th_lo, ymax = th_hi, fill = "#76b7b2", alpha = 0.14) +
  geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(colour = clade), size = 1.0, alpha = 0.5, stroke = 0) +
  geom_line(data = curve_d, aes(nc, y), colour = "black", linewidth = 0.85,
            inherit.aes = FALSE) +
  geom_hline(yintercept = th_central, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("core heterozygosity ", pi)),
       title = "B  The neutral+gBGC ceiling fitted to the upper quantile",
       subtitle = sprintf(paste0("curve: one-parameter fit at \u03c4 = 0.99, weights log\u2081\u2080N\u1d04, A = %.3f\n",
                                 "band: measured-parameter prediction on this scale [%.3f, %.3f], central %.3f"),
                          A, th_lo, th_hi, th_central)) +
  theme_lewontin()

fig <- (pA / pB) + plot_layout(guides = "keep") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.spacing.x = unit(1.5, "mm"))

save_fig(fig, "results/vgp500/v1/figs/fig01_plateau.pdf", width_mm = 180,
         height_mm = 170)

## ---- supplement table for the quantile sweep ---------------------------
write.table(tau_tab, "results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote fig01_plateau (vector) and ceiling_total_quantile_fit.tsv\n")
