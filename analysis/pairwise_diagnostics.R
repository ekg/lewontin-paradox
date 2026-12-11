#!/usr/bin/env Rscript
# fig19 (supplement): contrast-level diagnostics for the PAIRWISE-RELATIVE
# conversion-asymmetry PGLS (main-text Fig. 7's analysis).
#
# Regenerated per review: the earlier fig19 was the diagnostics for the
# WITHDRAWN per-species asym ~ log10 Ne_gc analysis. The committed claim is
# now the pooled PGLS of signed pairwise asymmetry on the log10 Ne
# difference (canonical orientation, one row per pair: +0.0543/decade,
# p = 3.7e-9, n = 325 pairs). This figure shows its diagnostics:
#   (A) the independent-contrast scatter (asym contrasts vs dNe contrasts)
#       with the through-origin fit;
#   (B) the LOO slope distribution (leave-one-contrast-out);
#   (C) signal concentration: top-1/5/10 contrast shares of squared
#       contribution (is the slope one-contrast-driven?).
#
# Sources: divergence_v2.tsv, ne_gccons_swdef.tsv, official VGP tree.
# Usage: Rscript analysis/pairwise_diagnostics.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")

dv$asym <- n(dv$asym_noncpg)
dv$Ne_q <- ne$Ne_gc[match(dv$key, ne$key)]
dv$Ne_o <- ne$Ne_gc[match(dv$out_key, ne$key)]
dv <- dv[is.finite(dv$asym) & is.finite(dv$Ne_q) & is.finite(dv$Ne_o) &
         dv$Ne_q > 0 & dv$Ne_o > 0, ]
dv$dNe <- log10(dv$Ne_q) - log10(dv$Ne_o)
dv$pid <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"),
                 dv$key, dv$out_key)
canon <- dv[order(dv$pid, dv$key), ]
canon <- canon[!duplicated(canon$pid), ]
canon$tip <- vapply(canon$key, function(k) if (k %in% tree$tip.label) k else {
  h <- tree$tip.label[startsWith(tree$tip.label, paste0(k, "_"))]
  if (length(h) == 1) h else NA_character_ }, "")
canon <- canon[!is.na(canon$tip) & !duplicated(canon$tip), ]

tr <- drop.tip(tree, setdiff(tree$tip.label, canon$tip))
o <- match(tr$tip.label, canon$tip)
yc <- pic(canon$asym[o], tr); xc <- pic(canon$dNe[o], tr)

f <- lm(yc ~ xc + 0); cf <- summary(f)$coeff
contrib <- (xc * cf[1, 1])^2; tot <- sum(contrib)
top_share <- function(k) sum(sort(contrib, decreasing = TRUE)[1:k]) / tot
loo <- vapply(seq_along(xc), function(i) coef(lm(yc[-i] ~ xc[-i] + 0))[1], numeric(1))

cat(sprintf("pooled pairwise PGLS: slope %+.4f (p = %.2g), n_contrasts = %d\n",
            cf[1, 1], cf[1, 4], length(xc)))
cat(sprintf("  signal concentration: top1 %.1f%% top5 %.1f%% top10 %.1f%% of squared contribution\n",
            100 * top_share(1), 100 * top_share(5), 100 * top_share(10)))
cat(sprintf("  LOO slopes: min %+.4f  median %+.4f  max %+.4f  sign flips %d/%d\n",
            min(loo), median(loo), max(loo), sum(sign(loo) != sign(cf[1, 1])), length(loo)))

png("results/vgp500/v1/figs/fig19_contrast_diagnostics.png", width = 1800, height = 1300, res = 170)
par(mfrow = c(1, 3), mar = c(4.6, 4.4, 3.2, 1.0))
plot(xc, yc, pch = 19, col = rgb(0.15, 0.35, 0.6, 0.55), cex = 0.8,
     xlab = "Δlog₁₀ Nₑ contrasts", ylab = "pairwise-asymmetry contrasts",
     main = sprintf("(A) contrasts + fit: %+.4f/dec (p=%.1e, n=%d)", cf[1, 1], cf[1, 4], length(xc)))
abline(0, cf[1, 1], lwd = 2.2, col = "#cc3311"); abline(0, 0, lty = 2, col = "grey50")
hist(yc, breaks = 40, col = "grey85", border = "white",
     xlab = "pairwise-asymmetry contrasts", main = "(B) contrast distribution")
hist(loo, breaks = 40, col = "#76b7b2", border = "white",
     xlab = "LOO slope", main = sprintf("(C) LOO stability (flips %d/%d)",
       sum(sign(loo) != sign(cf[1, 1])), length(loo)))
abline(v = cf[1, 1], lwd = 2, col = "#cc3311")
dev.off()
cat("wrote results/vgp500/v1/figs/fig19_contrast_diagnostics.png\n")
