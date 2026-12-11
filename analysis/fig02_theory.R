#!/usr/bin/env Rscript
# Fig 2 -- the formalism, visualised (2x2).
# A: the crossover family.      B: the single-site stratum prediction.
# C: the measured-parameter band. D: the tract-level phase reversal.
source("analysis/theme_lewontin.R")

MU <- 1e-8
U_MEAS <- c(7.0e-6, 8.75e-6)      # Halldorsson 2016 / Narasimhan 2017
D_MEAS <- c(0.176, 0.18)          # 67.6-68% GC transmission
CEIL_WS_CENTRAL <- 0.0071
CEIL_FIT_WS <- 0.012176

## ---- A: crossover family -------------------------------------------------
ne  <- 10^seq(1, 15, length.out = 400)
uds <- c(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5)
dA  <- do.call(rbind, lapply(uds, function(ud) data.frame(
  ne = ne, pi = 4 * ne * MU / (1 + 4 * ne * ud), ud = factor(ud, levels = uds))))
dA_neutral <- data.frame(ne = ne, pi = 4 * ne * MU)

pA <- ggplot(dA, aes(ne, pi, colour = ud)) +
  geom_line(data = dA_neutral, aes(ne, pi), inherit.aes = FALSE,
            colour = "grey45", linetype = "dashed", linewidth = 0.45) +
  annotate("text", x = 30, y = 4 * 30 * MU * 22, label = "neutral  4N\u2091\u03bc",
           hjust = 0, size = 2.3, colour = "grey35") +
  geom_line(linewidth = 0.6) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  scale_colour_viridis_d(option = "D", direction = -1, end = 0.85) +
  labs(x = expression(italic(N)[e]), y = expression(paste(pi, " at W/S sites")),
       title = "A  The crossover family",
       subtitle = "each curve plateaus at \u03bc/(u\u03b4) beyond N\u2091 = 1/(4u\u03b4)",
       colour = expression(u*delta)) +
  theme_lewontin() + theme(legend.position = "right")

## ---- B: stratum prediction ----------------------------------------------
X <- 0.6; ud_b <- 1e-7; ne_b <- 10^seq(1, 15, length.out = 300)
dB <- rbind(
  data.frame(ne = ne_b, pi = X * 4 * ne_b * MU / (1 + 4 * ne_b * ud_b),
             stratum = "GC-changing (saturates)"),
  data.frame(ne = ne_b, pi = (1 - X) * 4 * ne_b * MU,
             stratum = "GC-conserving (keeps scaling)"))

pB <- ggplot(dB, aes(ne, pi, colour = stratum, linetype = stratum)) +
  geom_vline(xintercept = 1 / (4 * ud_b), linetype = "dotted",
             colour = "grey40", linewidth = 0.4) +
  geom_line(linewidth = 0.65) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  scale_colour_manual(values = c("GC-changing (saturates)" = CLADE_COL[["Mammals"]],
                                 "GC-conserving (keeps scaling)" = CLADE_COL[["Fish"]])) +
  scale_linetype_manual(values = c("GC-changing (saturates)" = "solid",
                                   "GC-conserving (keeps scaling)" = "22")) +
  labs(x = expression(italic(N)[e]), y = expression(paste(pi, " per aligned column")),
       title = "B  The single-site prediction",
       subtitle = "through the crossover the strata decouple: the touchable class saturates") +
  theme_lewontin() + theme(legend.position = "right")

## ---- C: measured-parameter band ----------------------------------------
dd <- data.frame(delta = seq(0.04, 0.50, length.out = 300))
dC <- do.call(rbind, lapply(U_MEAS, function(u) data.frame(
  delta = dd$delta, ceiling = MU / (u * dd$delta), u = factor(u))))
dC$lab <- factor(sprintf("u = %.2e per bp per gen", as.numeric(as.character(dC$u))))

pC <- ggplot(dC, aes(delta, ceiling, colour = lab)) +
  annotate("rect", xmin = D_MEAS[1], xmax = D_MEAS[2], ymin = 0, ymax = Inf,
           fill = "#76b7b2", alpha = 0.20) +
  annotate("text", x = mean(D_MEAS), y = 0.0016, label = "measured",
           size = 2.1, hjust = 0.5, colour = "#3d7d76", angle = 90) +
  geom_hline(yintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.5) +
  geom_hline(yintercept = CEIL_FIT_WS, linetype = "dotted", linewidth = 0.45) +
  geom_line(linewidth = 0.65) +
  scale_x_continuous(limits = c(0.03, 0.52), expand = c(0, 0)) +
  scale_y_log10(labels = label_log(), breaks = c(1e-4, 1e-3, 1e-2)) +
  scale_colour_manual(values = c(CLADE_COL[["Fish"]], CLADE_COL[["Mammals"]])) +
  labs(x = expression(paste("per-conversion GC bias ", delta)),
       y = expression(paste("W/S ceiling ", mu/(u*delta))),
       title = "C  Where the measured parameters put the ceiling",
       subtitle = "dashed: measured central 0.0071   \u00b7   dotted: fitted 0.0122") +
  theme_lewontin() + theme(legend.position = "right")

## ---- D: tract phase reversal (two columns, minimal text) ---------------
col <- function(cx, s2) {
  list(bars = data.frame(xmin = cx - 0.80, xmax = cx + 0.80,
                         ymin = c(1.60, 2.60), ymax = c(2.10, 3.10)),
       bases = data.frame(x = cx + c(-0.38, 0.38, -0.38, 0.38),
                          y = c(1.85, 1.85, 2.85, 2.85),
                          b = c("A", s2, "G", ifelse(s2 == "C", "C", "G"))),
       arrow = data.frame(x = cx - 0.38, xend = cx - 0.38, y = 2.18, yend = 2.52),
       ride  = ifelse(s2 == "C", "C rides", "G rides"))
}
c1 <- col(1.55, "C"); c2 <- col(4.05, "G")
bars <- rbind(c1$bars, c2$bars); bases <- rbind(c1$bases, c2$bases)
arrows <- rbind(c1$arrow, c2$arrow); bases$strong <- bases$b %in% c("G", "C")

pD <- ggplot() +
  annotate("rect", xmin = c1$bars$xmin[1] - 0.10, xmax = c1$bars$xmax[1] + 0.10,
           ymin = 1.45, ymax = 3.25, fill = NA, colour = "#3288BD",
           linetype = "22", linewidth = 0.35) +
  annotate("rect", xmin = c2$bars$xmin[1] - 0.10, xmax = c2$bars$xmax[1] + 0.10,
           ymin = 1.45, ymax = 3.25, fill = NA, colour = "#3288BD",
           linetype = "22", linewidth = 0.35) +
  geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "grey97", colour = "grey60", linewidth = 0.3) +
  geom_text(data = bases, aes(x = x, y = y, label = b, colour = strong),
            size = 2.9, fontface = "bold") +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(1.1, "mm")), colour = "grey30",
               linewidth = 0.35) +
  scale_colour_manual(values = c(`TRUE` = CLADE_COL[["Mammals"]],
                                 `FALSE` = "grey35"), guide = "none") +
  annotate("text", x = 1.55, y = 3.48, label = "site 1: W/S", size = 2.0,
           colour = "grey30") +
  annotate("text", x = 4.05, y = 3.48, label = "site 2: conserved", size = 2.0,
           colour = "grey30") +
  annotate("text", x = 1.55, y = 1.20, label = c1$ride, size = 2.3) +
  annotate("text", x = 4.05, y = 1.20, label = c2$ride, size = 2.3) +
  coord_cartesian(xlim = c(0.35, 5.25), ylim = c(0.95, 3.65)) +
  labs(title = "D  Repair acts on tracts",
       subtitle = "same bias at site 1, different conserved allele riding at site 2") +
  theme_lewontin() +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        axis.ticks = element_blank(), panel.grid = element_blank(),
        panel.border = element_blank())

fig <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1))
save_fig(fig, "results/vgp500/v1/figs/fig02_theory.pdf", width_mm = 180, height_mm = 150)
cat("wrote fig02_theory (vector, 4 panels)\n")
