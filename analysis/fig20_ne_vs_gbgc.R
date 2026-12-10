#!/usr/bin/env Rscript
# fig20 (manuscript Figure 7): GC-biased conversion intensity vs CENSUS size.
#
# Remake (operator request): x axis is log10 actual census size Nc, not the
# derived Ne_gc. Rationale: Ne_gc = pi_gccons/(4 mu) is built from the same
# polymorphism data as the rest of the survey and is only weakly related to
# census (Spearman rho = 0.44, n = 258); a gradient against Ne_gc is a
# statement about that axis, not about demography. The census axis is the
# non-circular one.
#
# y = substitution-level conversion asymmetry, CpG-excluded
#     (GC-increasing minus GC-decreasing fraction; null = 0).
# Result on this axis: flat (rho = 0.025, OLS slope +0.00046/decade,
# p = 0.85, n = 259). The fish gradient seen against Ne_gc does not exist
# against census size.
#
# Sources:
#   divergence_v2.tsv            asym_noncpg per species (analysis/run_divergence.sh)
#   analysis_dataset_primary_swdef.tsv  census (nc_value) and class
# Usage: Rscript analysis/fig20_ne_vs_gbgc.R
n <- function(x) suppressWarnings(as.numeric(x))

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

ds$k2   <- key_of(ds$species)
fin     <- is.finite(n(ds$nc_value))
lu      <- unique(ds[fin, c("k2", "nc_value", "class")])
m       <- merge(dv, lu, by.x = "key", by.y = "k2")
m$asym  <- n(m$asym_noncpg)
m$nc    <- n(m$nc_value)
m       <- m[is.finite(m$asym) & m$nc > 0, ]
m$lnc   <- log10(m$nc)

pool <- function(cl) { cl <- tolower(cl)
  ifelse(cl %in% c("actinopterygii","teleostei","chondrostei","holostei","actinopteri"), "fish",
  ifelse(cl %in% c("reptilia","squamata","testudines"), "reptilia", cl)) }
m$clade <- pool(m$class)
tab <- table(m$clade)
m$clade[m$clade %in% names(tab)[tab < 15]] <- "other"
COLS <- c(fish = "#2b83ba", mammalia = "#d7191c", aves = "#fdae61",
          amphibia = "#008837", reptilia = "#7b3294", other = "#999999")

st <- summary(lm(asym ~ lnc, m))$coeff
rho <- cor(m$asym, m$lnc, method = "spearman")
cat(sprintf("census axis: slope %+.5f/decade (p = %.3g), spearman %.3f, n = %d\n",
            st[2, 1], st[2, 4], rho, nrow(m)))

png("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width = 1900, height = 1350, res = 175)
par(mar = c(4.6, 4.8, 3.4, 1.4))
plot(m$lnc, m$asym, pch = 19, cex = 0.75,
     col = adjustcolor(COLS[m$clade], 0.55), bty = "l",
     xlab = expression(paste(log[10], " actual census size ", N[c])),
     ylab = "GC-biased conversion intensity\n(GC-increasing minus GC-decreasing, CpG excluded)",
     main = "Conversion intensity is flat against census size")
abline(h = 0, lty = 2, col = "grey40", lwd = 1.2)
xs <- seq(min(m$lnc), max(m$lnc), length.out = 100)
pr <- predict(lm(asym ~ lnc, m), newdata = data.frame(lnc = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])),
        col = adjustcolor("black", 0.12), border = NA)
lines(xs, pr[, "fit"], lwd = 2.6, col = "black")
ns <- table(m$clade)
leg <- c(sprintf("pooled: %+.4f/decade (p = %.2f), n = %d, spearman %.2f",
                 st[2, 1], st[2, 4], nrow(m), rho),
         "null: no conversion bias (asym = 0)",
         sprintf("%s (n = %d)", names(ns), as.integer(ns)))
legend("topleft", legend = leg, bty = "n", cex = 0.88,
       lty = c(1, 2, rep(NA, length(ns))), lwd = c(2.6, 1.2, rep(NA, length(ns))),
       pch = c(NA, NA, rep(19, length(ns))),
       col = c("black", "grey40", COLS[names(ns)]))
dev.off()
cat("wrote results/vgp500/v1/figs/fig20_ne_vs_gbgc.png\n")
