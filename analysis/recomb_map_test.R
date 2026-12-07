#!/usr/bin/env Rscript
# Within-genome gBGC test against a REAL recombination map (not a proxy).
#
# usage: recomb_map_test.R windows.tsv rates.tsv label
# windows.tsv : output of bin/window_classes (no header)
# rates.tsv   : output of project_map.awk (no header): seq win_start n cM spans...
# statistic   : GC-changing / GC-conserving substitution ratio per window,
#               CpG-heavy windows excluded. Predicted: HIGHER recombination ->
#               LOWER ratio (gBGC erases GC-changing heterozygosity).
a <- commandArgs(trailingOnly = TRUE)
wf <- a[1]; rf <- a[2]; label <- if (length(a) > 2) a[3] else "map"
w <- read.delim(wf, header = FALSE, stringsAsFactors = FALSE)
names(w) <- c("seq","start","end","aligned","AT","CG","AG","CT","AC","GT","cpg","cpgAT","cpgCG")
r <- read.delim(rf, header = FALSE, stringsAsFactors = FALSE)
names(r) <- c("seq","start","n","mcmspan","fcmspan","pspan","male","female")
w$chg <- w$AG + w$CT + w$AC + w$GT
w$con <- w$AT + w$CG
w$cpgfrac <- w$cpg / pmax(1, w$chg + w$con)
w <- w[w$aligned > 20000 & w$con > 100 & w$cpgfrac < 0.20, ]
m <- merge(w, r, by = c("seq","start"))
m$ratio <- m$chg / m$con
m <- m[m$n >= 5 & m$pspan > 1000000, ]
cat(sprintf("\n=== %s ===\n", label))
cat(sprintf("  joined windows: %d  (markers per window: median %.0f)\n", nrow(m), median(m$n)))
for (v in c("male","female")) {
    ct <- cor.test(m[[v]], m$ratio, method = "spearman")
    cat(sprintf("  ratio vs %s cM/Mb: rho=%+.3f  p=%.3g\n", v, ct$estimate, ct$p.value))
}
q <- tapply(m$ratio, cut(m$male, quantile(m$male, seq(0,1,0.2)), include.lowest = TRUE,
                         labels = c("q1_low","q2","q3","q4","q5_high")), median)
cat("  median ratio by recombination-rate quintile (low to high rho):\n")
print(round(q, 4))
ct <- cor.test(m$male, m$chg / (m$chg + m$con), method = "spearman")
cat(sprintf("  GC-changing share vs cM/Mb: rho=%+.3f  p=%.3g\n", ct$estimate, ct$p.value))
