#!/usr/bin/env Rscript
# fig20 (manuscript Figure 7): conversion asymmetry is PAIRWISE-RELATIVE.
#
# REGENERATED per review: the earlier version plotted focal-species asym
# vs Ne_gc with per-clade PGLS lines and the withdrawn "positive in all
# three major clades" / census-drift-leak titles. The divergence
# pipeline uses one extant relative per focal species, so the asymmetry
# of a pair depends on BOTH species' Ne — the committed analysis is the
# pooled PGLS of signed pairwise asymmetry on the log10 Ne difference
# (canonical orientation, one row per pair):
#   pooled +0.0543/decade (p = 3.7e-9, n = 325 pairs;
#   clustered two-row sensitivity +0.036, p = 0.0018).
# Per-clade slopes are method-dependent and shown as EXPLORATORY
# annotations only (canonical PGLS: fishes +0.0745 p=0.002, aves
# +0.0498 p=0.001, mammals n.s.; clustered keeps a different subset).
# The census-difference panel is retired: outgroup census values are
# mostly absent, so a pair-level census axis is infeasible.
#
# Sources: divergence_v2.tsv, ne_gccons_swdef.tsv, dataset (class),
#          official VGP tree (for the PGLS numbers, from
#          swdef_audit/pairwise_asym_pgls.tsv).
# Usage: Rscript analysis/fig20_ne_vs_gbgc.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]

dv$asym <- n(dv$asym_noncpg)
dv$Ne_q <- ne$Ne_gc[match(dv$key, ne$key)]
dv$Ne_o <- ne$Ne_gc[match(dv$out_key, ne$key)]
dv$class <- ds$class[match(dv$key, key_of(ds$species))]
dv <- dv[is.finite(dv$asym) & is.finite(dv$Ne_q) & is.finite(dv$Ne_o) &
         dv$Ne_q > 0 & dv$Ne_o > 0 & !is.na(dv$class), ]
dv$dNe <- log10(dv$Ne_q) - log10(dv$Ne_o)

# canonical orientation: lexicographically-smaller query key per pair
dv$pid <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"),
                 dv$key, dv$out_key)
canon <- dv[order(dv$pid, dv$key), ]
canon <- canon[!duplicated(canon$pid), ]

FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri",
          "elasmobranchii","holocephali","myxini","petromyzonti")
cl_of <- function(cc) { cc <- tolower(cc)
  if (cc %in% FISH) "fish" else if (cc %in% c("reptilia","squamata","testudines")) "reptilia" else cc }
canon$clade <- vapply(canon$class, cl_of, "")
tab <- table(canon$clade); canon$clade[canon$clade %in% names(tab)[tab < 15]] <- "other"
COLS <- c(fish = "#2b83ba", mammalia = "#d7191c", aves = "#fdae61",
          amphibia = "#008837", reptilia = "#7b3294", other = "#999999")

# committed PGLS numbers (swdef_audit/pairwise_asym_pgls.tsv)
PG <- list(pooled = c(slope = 0.0543, p = 3.7e-9, n = 325),
           fish = c(0.0745, 0.002), aves = c(0.0498, 0.0012), mammalia = c(0.0247, 0.153))

png("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width = 1900, height = 1350, res = 175)
par(mar = c(4.8, 4.8, 3.4, 1.2))
plot(canon$dNe, canon$asym, pch = 19, cex = 0.7,
     col = adjustcolor(COLS[canon$clade], 0.55), bty = "l",
     xlab = expression(paste(Delta, log[10], " ", N[e], "  (query − outgroup, canonical orientation)")),
     ylab = "signed pairwise conversion asymmetry\n(GC-increasing minus GC-decreasing, CpG-excluded)",
     main = "Conversion asymmetry is pairwise-relative:\nit rises with the Nₑ difference between the compared species")
abline(h = 0, lty = 2, col = "grey40", lwd = 1.1)
m <- lm(asym ~ dNe, canon)
xs <- seq(min(canon$dNe), max(canon$dNe), length.out = 100)
pr <- predict(m, newdata = data.frame(dNe = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])),
        col = adjustcolor("black", 0.10), border = NA)
lines(xs, pr[, "fit"], lwd = 2.2, col = "black")
mtext(sprintf("pooled PGLS %+.4f/decade (p = %.1e, n = %d pairs); OLS band shown for display",
              PG$pooled["slope"], PG$pooled["p"], PG$pooled["n"]),
      side = 3, line = -1.2, cex = 0.85, adj = 0.02)
mtext("exploratory per-clade (method-dependent): fishes +0.074 (p=0.002); aves +0.050 (p=0.001); mammals n.s.",
      side = 1, line = -1.0, cex = 0.75, adj = 0.98, col = "grey30")
legend("topleft", legend = sprintf("%s (n=%d)", names(table(canon$clade)),
       as.integer(table(canon$clade))), bty = "n", cex = 0.85, pch = 19,
       col = COLS[names(table(canon$clade))])
dev.off()
cat(sprintf("wrote results/vgp500/v1/figs/fig20_ne_vs_gbgc.png (n=%d pairs)\n", nrow(canon)))
