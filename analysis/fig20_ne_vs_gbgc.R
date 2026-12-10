#!/usr/bin/env Rscript
# fig20 (manuscript Figure 7): conversion intensity — two axes, two questions.
#
# Panel A: asym vs actual census size Nc. Null: the compressor severs drift
#          from census, so conversion intensity should NOT track demography.
#          Result: flat (slope +0.0005/decade, p = 0.85, rho = 0.025, n = 259).
# Panel B: asym vs Ne_gc (derived from GC-conserving polymorphism). This is
#          the THEORY-NATIVE axis for substitution-level responses:
#          gamma = 4*Ne*u*delta is defined on the coalescent Ne. The fish
#          signal (conversion intensity rises with Ne in fishes) lives here.
#
# Axis-legitimacy rule (manuscript Notation): for pi-responses Ne_gc is
# circular (use Nc); for substitution-level responses Ne_gc is the correct
# coalescent-Ne proxy. Same y, same clade colors on both panels; within-clade
# fits drawn on B only; both verdicts annotated.
#
# Sources: divergence_v2.tsv (asym_noncpg), analysis_dataset_primary_swdef.tsv
#          (census, class), ne_gccons_swdef.tsv (Ne_gc).
# Usage: Rscript analysis/fig20_ne_vs_gbgc.R
n <- function(x) suppressWarnings(as.numeric(x))

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
ds <- ds[ds$species != "?", ]
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

ds$k2 <- key_of(ds$species)
lu <- unique(ds[is.finite(n(ds$nc_value)), c("k2", "nc_value", "class")])
m <- merge(dv, lu, by.x = "key", by.y = "k2")
m <- merge(m, ne[, c("key", "Ne_gc")], by.x = "key", by.y = "key", all.x = TRUE)
m$asym <- n(m$asym_noncpg); m$nc <- n(m$nc_value)
m <- m[is.finite(m$asym) & m$nc > 0, ]
m$lnc <- log10(m$nc)

pool <- function(cl) { cl <- tolower(cl)
  ifelse(cl %in% c("actinopterygii","teleostei","chondrostei","holostei","actinopteri"), "fish",
  ifelse(cl %in% c("reptilia","squamata","testudines"), "reptilia", cl)) }
m$clade <- pool(m$class)
tab <- table(m$clade); m$clade[m$clade %in% names(tab)[tab < 15]] <- "other"
COLS <- c(fish = "#2b83ba", mammalia = "#d7191c", aves = "#fdae61",
          amphibia = "#008837", reptilia = "#7b3294", other = "#999999")

stA <- summary(lm(asym ~ lnc, m))$coeff
rhoA <- cor(m$asym, m$lnc, method = "spearman")
png("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width = 2400, height = 1250, res = 175)
par(mfrow = c(1, 2), mar = c(4.6, 4.8, 3.2, 1.0))

# ---- Panel A: census axis (the null) ----
plot(m$lnc, m$asym, pch = 19, cex = 0.7, col = adjustcolor(COLS[m$clade], 0.55),
     bty = "l", xlab = expression(paste(log[10], " actual census size ", N[c])),
     ylab = "conversion intensity\n(GC-increasing minus GC-decreasing, CpG-excluded)",
     main = sprintf("A.  vs census: flat\nslope %+.4f/decade (p = %.2f), rho = %.2f, n = %d",
                    stA[2, 1], stA[2, 4], rhoA, nrow(m)))
abline(h = 0, lty = 2, col = "grey40", lwd = 1.1)
xs <- seq(min(m$lnc), max(m$lnc), length.out = 100)
pr <- predict(lm(asym ~ lnc, m), newdata = data.frame(lnc = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])), col = adjustcolor("black", 0.10), border = NA)
lines(xs, pr[, "fit"], lwd = 2.2, col = "black")
legend("topleft", legend = sprintf("%s (n=%d)", names(table(m$clade)),
       as.integer(table(m$clade))), bty = "n", cex = 0.8, pch = 19,
       col = COLS[names(table(m$clade))])

# ---- Panel B: coalescent-Ne axis (theory-native; the fish signal) ----
b <- m[is.finite(m$Ne_gc) & m$Ne_gc > 0, ]
b$lne <- log10(b$Ne_gc)
stB <- summary(lm(asym ~ lne, b))$coeff
rhoB <- cor(b$asym, b$lne, method = "spearman")
plot(b$lne, b$asym, pch = 19, cex = 0.7, col = adjustcolor(COLS[b$clade], 0.55),
     bty = "l", xlab = expression(paste(log[10], " ", N[e], " from GC-conserving π (coalescent axis)")),
     ylab = "", yaxt = "n",
     main = sprintf("B.  vs derived Ne: drift signal in mammals (fish null)\nslope %+.4f/decade (p = %.2g), rho = %.2f, n = %d",
                    stB[2, 1], stB[2, 4], rhoB, nrow(b)))
axis(2, labels = FALSE)
abline(h = 0, lty = 2, col = "grey40", lwd = 1.1)
xs <- seq(min(b$lne), max(b$lne), length.out = 100)
pr <- predict(lm(asym ~ lne, b), newdata = data.frame(lne = xs), interval = "confidence")
polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])), col = adjustcolor("black", 0.10), border = NA)
lines(xs, pr[, "fit"], lwd = 2.2, col = "black")
for (g in c("fish", "mammalia", "aves")) {
  s <- b[b$clade == g, ]
  if (nrow(s) < 15) next
  mm <- lm(asym ~ lne, s); cx <- seq(min(s$lne), max(s$lne), length.out = 60)
  lines(cx, predict(mm, newdata = data.frame(lne = cx)), lwd = 2.0, col = COLS[g])
}
mtext("two axes, two questions:  demography (A) vs drift (B)", side = 3,
      outer = TRUE, line = -1.5, cex = 1.1)
dev.off()
cat(sprintf("A: slope %+.5f (p=%.3g) rho=%.3f n=%d | B: slope %+.5f (p=%.3g) rho=%.3f n=%d\n",
            stA[2,1], stA[2,4], rhoA, nrow(m), stB[2,1], stB[2,4], rhoB, nrow(b)))
cat("wrote results/vgp500/v1/figs/fig20_ne_vs_gbgc.png\n")
