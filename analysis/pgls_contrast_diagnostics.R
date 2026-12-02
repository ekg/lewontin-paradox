#!/usr/bin/env Rscript
# Contrast-level diagnostics for the independent-contrasts regressions.
#
# The phylogenetic contrast is the right unit of analysis here: species are not
# independent, and raw OLS is dominated by between-clade differences (including
# a technical artefact, outgroup distance, in the divergence analysis). So the
# question is not "does OLS agree" but "is the contrast-level signal structural
# or is it a handful of points".
#
# For each statistic this reports:
#   - contrast distribution (mean, sd, skew, share of squared signal in the
#     largest 1/5/10 contrasts)
#   - leave-one-out slope stability
#   - Cook's distance (max, and how many contrasts exceed the 4/n rule)
#   - slopes by clade, so no single group can carry the result unseen
#
# Usage: pgls_contrast_diagnostics.R [outdir]
suppressPackageStartupMessages({ library(ape) })

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "results/vgp500/v1"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
TREE <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
NC   <- "/moosefs/erikg/vgp/pri_alt/census/nc_master.tsv"

key_of <- function(s) {
  w <- strsplit(tolower(gsub("[()]", "", s)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_")
}
nc <- read.delim(NC, sep = "\t", quote = "")
ncv <- tapply(suppressWarnings(as.numeric(nc$nc_value)), vapply(nc$species, key_of, ""),
              function(x) x[1])

# real clades, not genera: genus-level grouping leaves almost every group below
# the minimum contrast count
cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
clsv <- tapply(tolower(cls$class), vapply(cls$species, key_of, ""), function(x) x[1])
clade_of <- function(k) { v <- clsv[k]; ifelse(is.na(v), "other", v) }

load_stats <- function(file, ycol, label) {
  v <- read.delim(file, sep = "\t", stringsAsFactors = FALSE)
  v <- v[v$validated == "yes", ]
  d <- data.frame(key = v$key, y = suppressWarnings(as.numeric(v[[ycol]])),
                  stringsAsFactors = FALSE)
  d$nc <- ncv[d$key]
  d <- d[!is.na(d$nc) & is.finite(d$y), ]
  d$clade <- clade_of(d$key)
  d$label <- label
  d
}

# The two polarized/composition statistics
div <- load_stats("results/vgp500/v1/divergence.tsv", "asym_noncpg", "gBGC asymmetry (polarized)")

# transversion ratio R from the pri/alt run
v <- read.delim("results/vgp500/v1/variant_classes/full.tsv", sep = "\t", stringsAsFactors = FALSE)
v <- v[v$validated == "yes", ]
n <- function(x) suppressWarnings(as.numeric(x))
ac <- n(v$n_AC) - n(v$cpg_AC); gt <- n(v$n_GT) - n(v$cpg_GT)
at <- n(v$n_AT) - n(v$cpg_AT); cg <- n(v$n_CG) - n(v$cpg_CG)
v$R <- (ac + gt) / (at + cg)
R <- aggregate(cbind(R = v$R, fn = n(v$f_gc_changing_noncpg)) ~ species, data = v, FUN = mean)
R$key <- vapply(R$species, key_of, "")
R$nc <- ncv[R$key]; R$clade <- clade_of(R$key)
R <- R[!is.na(R$nc) & is.finite(R$R), ]
compo <- data.frame(key = R$key, y = R$fn, nc = R$nc, clade = R$clade,
                    label = "GC-changing share (CpG-excl)")
Rst <- data.frame(key = R$key, y = R$R, nc = R$nc, clade = R$clade,
                  label = "transversion ratio R")

tre <- read.tree(TREE)

diagnose <- function(d, ylab_name) {
  d <- d[d$key %in% tre$tip.label, ]
  d <- d[!duplicated(d$key), ]
  if (nrow(d) < 15) { cat(sprintf("\n%s: only %d species, skipped\n", ylab_name, nrow(d))); return(NULL) }
  tr <- drop.tip(tre, setdiff(tre$tip.label, d$key))
  o <- match(tr$tip.label, d$key)
  y <- pic(d$y[o], tr)
  x <- pic(log10(d$nc)[o], tr)
  fit <- lm(y ~ x + 0)
  cf <- summary(fit)$coefficients
  slope <- cf[1, 1]; pval <- cf[1, 4]

  # concentration of signal
  contrib <- (x * slope)^2
  ord <- order(contrib, decreasing = TRUE)
  tot <- sum(contrib)
  top <- function(k) round(100 * sum(contrib[ord[seq_len(min(k, length(ord)))]]), 1) / tot

  # leave-one-out stability
  loo <- vapply(seq_along(x), function(i) {
    coef(lm(y[-i] ~ x[-i] + 0))[1]
  }, numeric(1))

  # Cook's distance through the origin
  cd <- cooks.distance(fit)

  cat(sprintf("\n=== %s ===\n", ylab_name))
  cat(sprintf("  n contrasts %d | species %d\n", length(y), nrow(d)))
  cat(sprintf("  slope %+.5f (p=%.3g) | R2 %.3f\n", slope, pval, summary(fit)$r.squared))
  cat(sprintf("  contrasts: mean %+.4f sd %.4f skew %+.2f\n",
              mean(y), sd(y), (mean((y - mean(y))^3)) / sd(y)^3))
  cat(sprintf("  x-contrasts: mean %+.4f sd %.4f\n", mean(x), sd(x)))
  cat(sprintf("  signal concentration: top1 %.1f%% top5 %.1f%% top10 %.1f%% of squared contribution\n",
              top(1), top(5), top(10)))
  cat(sprintf("  LOO slope: min %+.5f median %+.5f max %+.5f | sign flips %d/%d\n",
              min(loo), median(loo), max(loo), sum(sign(loo) != sign(slope)), length(loo)))
  cat(sprintf("  Cook's D: max %.4f ; exceed 4/n: %d\n", max(cd), sum(cd > 4 / length(x))))
  cat("  slope by clade (>=8 contrasts):\n")
  for (g in unique(d$clade[o])) {
    sel <- d$clade[o] == g
    if (sum(sel) >= 15) {
      m <- lm(y[sel] ~ x[sel] + 0)
      cc <- summary(m)$coefficients
      cat(sprintf("    %-14s n=%3d slope=%+.5f p=%.3g\n", g, sum(sel), cc[1, 1], cc[1, 4]))
    }
  }
  invisible(list(d = d, y = y, x = x, slope = slope, loo = loo, top = c(top(1), top(5), top(10))))
}

a <- diagnose(div, "gBGC asymmetry (polarized substitution spectra)")
b <- diagnose(Rst, "transversion ratio R (pri/alt, CpG-excluded)")
c3 <- diagnose(compo, "GC-changing share (pri/alt, CpG-excluded)")

# ---- figure: the contrast image ----
png(file.path(outdir, "fig19_contrast_diagnostics.png"), width = 1800, height = 1300, res = 170)
par(mfrow = c(2, 2), mar = c(4.2, 4.4, 3, 1))

if (!is.null(a)) {
  plot(a$x, a$y, pch = 19, col = rgb(0.15, 0.35, 0.6, 0.55), cex = 0.8,
       xlab = "contrast in log10 census size", ylab = "contrast in gBGC asymmetry",
       main = sprintf("gBGC intensity vs Nc: independent contrasts (n=%d)\nslope %+.4f, p=%.3g",
                      length(a$x), a$slope,
                      summary(lm(a$y ~ a$x + 0))$coefficients[1, 4]))
  abline(0, a$slope, col = "black", lwd = 2)
  abline(h = 0, v = 0, col = "grey70", lty = 3)

  hist(a$y, breaks = 40, col = "grey85", border = "white",
       xlab = "contrast in gBGC asymmetry", main = "distribution of asymmetry contrasts")
  abline(v = 0, col = "grey40", lty = 2)

  hist(a$loo, breaks = 40, col = "#76b7b2", border = "white",
       xlab = "slope after removing one contrast", main = "leave-one-out stability")
  abline(v = a$slope, col = "black", lwd = 2, lty = 2)
  abline(v = 0, col = "red", lty = 3)

  # clade slopes on the contrast data
  dd <- a$d[match(names(a$y), a$d$key), ]
  clades <- table(dd$clade)
  keep <- names(clades)[clades >= 15]
  sl <- sapply(keep, function(g) {
    sel <- dd$clade == g
    if (sum(sel) < 15) return(NA_real_)
    lm(a$y[sel] ~ a$x[sel] + 0)$coefficients[1]
  })
  bp <- barplot(sl, horiz = TRUE, col = ifelse(sl > 0, "#4477aa", "#cc3311"),
                border = NA, xlab = "slope (per decade of Nc)",
                main = "slope by clade (>=15 contrasts)")
  abline(v = 0, col = "grey30")
}
dev.off()
cat(sprintf("\nwrote %s\n", file.path(outdir, "fig19_contrast_diagnostics.png")))
