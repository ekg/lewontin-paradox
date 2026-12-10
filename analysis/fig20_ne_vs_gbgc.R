#!/usr/bin/env Rscript
# fig20 (manuscript Figure 7): conversion intensity — two axes, two questions.
#
# Panel A: asym vs actual census size Nc. The compressor severs drift from
#          census, so conversion intensity should NOT track demography:
#          flat in mammals and birds (PGLS n.s.), with a small drift-leak
#          in fishes (+0.028/decade, p=0.001, n=33) whose census tracks Ne
#          most closely (rho=0.69, the strongest clade coupling).
# Panel B: asym vs Ne_gc — the THEORY-NATIVE axis for substitution-level
#          responses (gamma = 4*Ne*u*delta). Positive in ALL THREE major
#          clades under PGLS (authoritative per-clade numbers from
#          analysis/contrast_share_swdef.R: fish +0.0750 p=0.0049 n=139,
#          mammalia +0.0392 p=0.0024 n=109, aves +0.0453 p=0.0146 n=116).
#
# All slopes annotated are PGLS (independent contrasts, official VGP tree);
# the raw pooled OLS band is drawn for reference only.
#
# Sources: divergence_v2.tsv, analysis_dataset_primary_swdef.tsv,
#          ne_gccons_swdef.tsv, vgp_official_pruned_ours.nwk.
# Usage: Rscript analysis/fig20_ne_vs_gbgc.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
ds <- ds[ds$species != "?", ]
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")
ds$k2 <- key_of(ds$species)
lu <- unique(ds[is.finite(n(ds$nc_value)), c("k2", "nc_value", "class")])
m <- merge(dv, lu, by.x = "key", by.y = "k2")
m <- merge(m, ne[, c("key", "Ne_gc")], by = "key", all.x = TRUE)
m$asym <- n(m$asym_noncpg); m$nc <- n(m$nc_value); m$Ne <- n(m$Ne_gc)
m <- m[is.finite(m$asym) & m$nc > 0, ]
m$lnc <- log10(m$nc); m$lne <- log10(m$Ne)

FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri",
          "elasmobranchii","holocephali","myxini","petromyzonti")
m$clade <- ifelse(tolower(m$class) %in% FISH, "fish", tolower(m$class))
m$clade[m$clade %in% c("reptilia","squamata","testudines")] <- "reptilia"
tab <- table(m$clade); m$clade[m$clade %in% names(tab)[tab < 15]] <- "other"
COLS <- c(fish = "#2b83ba", mammalia = "#d7191c", aves = "#fdae61",
          amphibia = "#008837", reptilia = "#7b3294", other = "#999999")

# per-clade PGLS slope (independent contrasts)
map_tip <- function(k, tips) if (k %in% tips) k else {
  h <- tips[startsWith(tips, paste0(k, "_"))]; if (length(h) == 1) h else NA }
pgls_slope <- function(s, yv, xv) {
  s <- s[!is.na(s$tip) & is.finite(s[[yv]]) & is.finite(s[[xv]]) & !duplicated(s$tip), ]
  if (nrow(s) < 15) return(c(slope = NA, p = NA, n = nrow(s)))
  tr <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o <- match(tr$tip.label, s$tip)
  y <- pic(s[[yv]][o], tr); x <- pic(s[[xv]][o], tr)
  cf <- summary(lm(y ~ x + 0))$coeff
  c(slope = cf[1, 1], p = cf[1, 4], n = length(x))
}
m$tip <- vapply(m$key, map_tip, "", tips = tree$tip.label)

stA <- summary(lm(asym ~ lnc, m))$coeff
png("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width = 2400, height = 1250, res = 175)
par(mfrow = c(1, 2), mar = c(4.6, 4.8, 3.4, 1.0))

# ---- Panel A: census axis ----
plot(m$lnc, m$asym, pch = 19, cex = 0.7, col = adjustcolor(COLS[m$clade], 0.55),
     bty = "l", xlab = expression(paste(log[10], " actual census size ", N[c])),
     ylab = "conversion intensity\n(GC-increasing minus GC-decreasing, CpG-excluded)",
     main = "A.  vs census: flat in mammals and birds;\nsmall drift-leak in fishes (census tracks Nₑ there)")
abline(h = 0, lty = 2, col = "grey40", lwd = 1.1)
xs <- seq(min(m$lnc), max(m$lnc), length.out = 100)
pr <- predict(lm(asym ~ lnc, m), newdata = data.frame(lnc = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])), col = adjustcolor("black", 0.10), border = NA)
lines(xs, pr[, "fit"], lwd = 2.0, col = "black")
for (g in c("fish", "mammalia", "aves")) {
  s <- m[m$clade == g, ]
  r <- pgls_slope(s, "asym", "lnc")
  if (!is.na(r["p"]) && r["p"] < 0.05)
    mtext(sprintf("%s PGLS %+.3f/dec (p=%.3f, n=%d)", g, r["slope"], r["p"], r["n"]),
          side = 1, line = -1 - which(c("fish","mammalia","aves") == g), cex = 0.75,
          adj = 0.98, col = COLS[g])
}
legend("topleft", legend = sprintf("%s (n=%d)", names(table(m$clade)),
       as.integer(table(m$clade))), bty = "n", cex = 0.8, pch = 19,
       col = COLS[names(table(m$clade))])

# ---- Panel B: coalescent-Ne axis (theory-native) ----
b <- m[is.finite(m$Ne) & m$Ne > 0, ]
stB <- summary(lm(asym ~ lne, b))$coeff
plot(b$lne, b$asym, pch = 19, cex = 0.7, col = adjustcolor(COLS[b$clade], 0.55),
     bty = "l", xlab = expression(paste(log[10], " ", N[e], " from GC-conserving π (coalescent axis)")),
     ylab = "", yaxt = "n",
     main = "B.  vs derived Ne: positive in all three major clades\n(drift governs gBGC; fish steepest)")
axis(2, labels = FALSE)
abline(h = 0, lty = 2, col = "grey40", lwd = 1.1)
xs <- seq(min(b$lne), max(b$lne), length.out = 100)
pr <- predict(lm(asym ~ lne, b), newdata = data.frame(lne = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])), col = adjustcolor("black", 0.10), border = NA)
lines(xs, pr[, "fit"], lwd = 2.0, col = "black")
for (g in c("fish", "mammalia", "aves")) {
  s <- b[b$clade == g, ]
  r <- pgls_slope(s, "asym", "lne")
  if (!is.na(r["slope"]))
    mtext(sprintf("%s PGLS %+.3f/dec (p=%.3f, n=%d)", g, r["slope"], r["p"], r["n"]),
          side = 1, line = -1 - which(c("fish","mammalia","aves") == g), cex = 0.75,
          adj = 0.98, col = COLS[g])
}
dev.off()
cat("wrote results/vgp500/v1/figs/fig20_ne_vs_gbgc.png\n")
cat("panel A pooled raw:", sprintf("%+.4f (p=%.3g)", stA[2, 1], stA[2, 4]), "\n")
cat("panel B pooled raw:", sprintf("%+.4f (p=%.3g)", stB[2, 1], stB[2, 4]), "\n")
