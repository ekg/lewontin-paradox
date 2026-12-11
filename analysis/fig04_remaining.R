#!/usr/bin/env Rscript
# Figures 4-7, all ggplot2 + vector on the shared theme:
#   4 deficit      -- distance below the plateau
#   5 two-speed    -- fringe fraction and the three compartments
#   6 Ne vs Nc     -- the compression portrait
#   7 conversion   -- pairwise GC asymmetry against the Ne difference
source("analysis/theme_lewontin.R")

d  <- read_fig_data()
dc <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
L  <- 0.0165

## =================== Fig 4: the neutrality deficit ======================
dc$deficit <- -log10(dc$pi_total / L)
dc <- dc[order(-dc$pi_total), ]
dc$rank <- seq_len(nrow(dc))

p4a <- ggplot(dc, aes(rank, pi_total / L)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.45) +
  geom_point(aes(colour = clade), size = 1.1, alpha = 0.7, stroke = 0) +
  annotate("text", x = nrow(dc) * 0.55, y = 1.12, label = "the limit  L",
           size = 2.3, colour = "grey30") +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  labs(x = "species rank (closest to the plateau first)",
       y = expression(paste("realised fraction of ", L)),
       title = "A  Every species sits below the plateau",
       subtitle = sprintf("n = %d;  median %.0f%% of L", nrow(dc),
                          100 * median(dc$pi_total / L))) +
  theme_lewontin()

cc <- cor.test(dc$nc, dc$deficit, method = "spearman")
p4b <- ggplot(dc, aes(nc, deficit)) +
  geom_point(aes(colour = clade), size = 1.1, alpha = 0.65, stroke = 0,
             show.legend = FALSE) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
              linewidth = 0.6) +
  scale_x_log10(labels = label_log()) +
  clade_scale +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("deficit  ", -log[10](pi / L))),
       title = "B  The distance below is structured",
       subtitle = sprintf("ρ = %.2f (p = %.0e): small-census species sit farthest below",
                          unname(cc$estimate), cc$p.value)) +
  theme_lewontin()

f4 <- (p4a | p4b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(f4, "results/vgp500/v1/figs/fig04_deficit.pdf", width_mm = 180, height_mm = 85)

## =================== Fig 5: the two-speed genome ========================
dm <- subset(d, has_census & !is.na(f_fringe))
dm$dec <- floor(log10(dm$nc))
cnt <- aggregate(f_fringe ~ dec, data = dm, FUN = length)
med <- aggregate(f_fringe ~ dec, data = dm, FUN = median)
med$nc <- 10^(med$dec + 0.5)
med <- med[cnt$f_fringe >= 20, ]          # only decades with enough species

p5a <- ggplot(dm, aes(nc, f_fringe)) +
  geom_point(aes(colour = clade), size = 1.0, alpha = 0.45, stroke = 0) +
  geom_line(data = med, aes(nc, f_fringe), colour = "black", linewidth = 0.7,
            inherit.aes = FALSE) +
  geom_point(data = med, aes(nc, f_fringe), colour = "black", size = 1.8,
             inherit.aes = FALSE) +
  scale_x_log10(labels = label_log()) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  clade_scale +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = "fast fringe as a fraction of aligned sequence",
       title = "A  The fringe shrinks as census grows",
       subtitle = sprintf("n = %d;  ρ = %.2f", nrow(dm),
                          unname(cor.test(dm$nc, dm$f_fringe, method = "spearman")$estimate))) +
  theme_lewontin()

cmp <- rbind(
  data.frame(species = dm$species, clade = dm$clade, comp = "core",  pi = dm$pi_core),
  data.frame(species = dm$species, clade = dm$clade, comp = "fringe", pi = dm$pi_fringe),
  data.frame(species = dm$species, clade = dm$clade, comp = "junk",  pi = dm$pi_junk))
cmp <- cmp[is.finite(cmp$pi) & cmp$pi > 0, ]
cmp$comp <- factor(cmp$comp, levels = c("core", "fringe", "junk"))

p5b <- ggplot(cmp, aes(comp, pi)) +
  geom_line(aes(group = species), colour = "grey80", linewidth = 0.18) +
  geom_boxplot(outlier.size = 0.4, width = 0.55, fill = NA,
               colour = "grey25", linewidth = 0.35) +
  scale_y_log10(labels = label_log()) +
  labs(x = NULL, y = expression(paste("heterozygosity ", pi, " within the compartment")),
       title = "B  The same species, measured three ways",
       subtitle = sprintf("n = %d; each grey line is one species", length(unique(cmp$species)))) +
  theme_lewontin()

f5 <- (p5a | p5b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(f5, "results/vgp500/v1/figs/fig05_two_speed.pdf", width_mm = 180, height_mm = 85)

## =================== Fig 6: Ne against Nc ===============================
dn <- subset(d, has_census & !is.na(Ne_gc) & Ne_gc > 0)
rr <- cor.test(log10(dn$nc), log10(dn$Ne_gc), method = "spearman")
ord <- which(dn$species_short %in% c("Electrona antarctica"))

p6 <- ggplot(dn, aes(nc, Ne_gc)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.45,
              colour = "grey40") +
  annotate("text", x = 1e8, y = 1e8 * 30, label = "Nₑ = Nc",
           size = 2.3, colour = "grey35", angle = 34) +
  geom_point(aes(colour = clade), size = 1.15, alpha = 0.68, stroke = 0) +
  geom_text(data = dn[ord, ], aes(label = species_short), size = 2.1,
            hjust = 1.10, colour = "grey15", show.legend = FALSE) +
  scale_x_log10(labels = label_log(), expand = expansion(mult = c(0.03, 0.22))) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("derived coalescent ", italic(N)[e])),
       title = "The compression, on the derived axis",
       subtitle = sprintf("n = %d;  ρ = %.2f;  derived Nₑ spans %.1f orders against %.1f for census",
                          nrow(dn), unname(rr$estimate),
                          diff(range(log10(dn$Ne_gc))), diff(range(log10(dn$nc))))) +
  theme_lewontin() + theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(p6, "results/vgp500/v1/figs/fig06_ne_vs_nc.pdf", width_mm = 180, height_mm = 100)

## =================== Fig 7: conversion intensity =======================
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "", fill = TRUE,
                 stringsAsFactors = FALSE)
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t",
                 quote = "", fill = TRUE)
dv$asym <- suppressWarnings(as.numeric(dv$asym_noncpg))
dv$Ne_q <- ne$Ne_gc[match(dv$key, ne$key)]
dv$Ne_o <- ne$Ne_gc[match(dv$out_key, ne$key)]
dv <- dv[is.finite(dv$asym) & is.finite(dv$Ne_q) & is.finite(dv$Ne_o) &
           dv$Ne_q > 0 & dv$Ne_o > 0, ]
dv$dNe <- log10(dv$Ne_q) - log10(dv$Ne_o)
dv$pid <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"), dv$key, dv$out_key)
dv <- dv[order(dv$pid, dv$key), ]
dv <- dv[!duplicated(dv$pid), ]
binom <- function(s) tolower(paste(strsplit(trimws(s), " +")[[1]][1:2], collapse = " "))
cmap  <- setNames(as.character(d$clade), vapply(d$species, binom, ""))
dv$clade <- factor(unname(cmap[vapply(dv$species, binom, "")]), levels = CLADE_ORDER)
dv$clade[is.na(dv$clade)] <- "Other"
dv <- dv[dv$clade != "Other" | !is.na(dv$clade), ]
lmfit <- lm(asym ~ dNe, data = dv)
ss <- summary(lmfit)

p7 <- ggplot(dv, aes(dNe, asym)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.45,
             colour = "grey40") +
  geom_point(aes(colour = clade), size = 1.3, alpha = 0.7, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black",
              fill = "grey75", linewidth = 0.6, alpha = 0.4) +
  clade_scale +
  labs(x = expression(paste("difference in log", ""[10], " ", italic(N)[e], " (query - outgroup)")),
       y = "pairwise GC asymmetry (non-CpG)",
       title = "Conversion intensity tracks the coalescent axis",
       subtitle = sprintf("one row per pair, n = %d;  slope %+.3f per decade (p = %.1e);  dashed: the no-bias null",
                          nrow(dv), coef(lmfit)[2], ss$coefficients[2, 4])) +
  theme_lewontin() + theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(p7, "results/vgp500/v1/figs/fig07_conversion.pdf", width_mm = 180, height_mm = 95)

cat(sprintf("wrote fig04-fig07 (vector)n  deficit rho %.2fn  fringe rho %.2fn  Ne-Nc rho %.2fn  asym slope %.4f p %.2e (n=%d)n",
            cc$estimate, cor(dm$nc, dm$f_fringe, method = "spearman"),
            rr$estimate, coef(lmfit)[2], ss$coefficients[2, 4], nrow(dv)))
