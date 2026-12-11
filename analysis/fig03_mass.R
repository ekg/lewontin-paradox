#!/usr/bin/env Rscript
# Fig 3 -- body mass as a census proxy: three panels that make the proxy explicit.
# A: pi vs adult body mass (the axis the survey is often read on)
# B: body mass vs actual census size (what "inverse proxy" means, measured)
# C: body mass vs derived coalescent Ne (the axis the theory would prefer)
source("analysis/theme_lewontin.R")

d  <- read_fig_data()
dm <- subset(d, has_mass & !is.na(mass_g) & mass_g > 0)
dc <- subset(dm, has_census & !is.na(pi_total) & pi_total > 0)
L  <- 0.0165

pc <- cor.test(log10(dc$mass_g), log10(dc$nc), method = "spearman")
pn <- cor.test(log10(dm$mass_g), log10(dm$Ne_gc), method = "spearman")

pa <- ggplot(dm, aes(mass_g, pi_total)) +
  geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.45) +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = "adult body mass (g)", y = expression(paste("core heterozygosity ", pi)),
       title = "A  Diversity vs body mass",
       subtitle = sprintf("n = %d", nrow(dm))) +
  theme_lewontin()

pb <- ggplot(dc, aes(mass_g, nc)) +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0,
             show.legend = FALSE) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = "adult body mass (g)", y = expression(paste("actual census size ", italic(N)[c])),
       title = "B  Mass vs census size",
       subtitle = sprintf("n = %d;  \u03c1 = %.2f (p = %.0e)",
                          nrow(dc), unname(pc$estimate), pc$p.value)) +
  theme_lewontin()

pcn <- ggplot(subset(dm, !is.na(Ne_gc)), aes(mass_g, Ne_gc)) +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.6, stroke = 0,
             show.legend = FALSE) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = "adult body mass (g)", y = expression(paste("derived ", italic(N)[e], " from GC-conserving ", pi)),
       title = "C  Mass vs derived N\u2091",
       subtitle = sprintf("n = %d;  \u03c1 = %.2f (p = %.0e)",
                          sum(!is.na(dm$Ne_gc)), unname(pn$estimate), pn$p.value)) +
  theme_lewontin()

fig <- (pa | pb | pcn) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.spacing.x = unit(1.2, "mm"))
save_fig(fig, "results/vgp500/v1/figs/fig03_mass.pdf", width_mm = 180, height_mm = 80)
cat(sprintf("wrote fig03_mass: rho(mass,Nc)=%.3f p=%.2e ; rho(mass,Ne_gc)=%.3f p=%.2e\n",
            pc$estimate, pc$p.value, pn$estimate, pn$p.value))
