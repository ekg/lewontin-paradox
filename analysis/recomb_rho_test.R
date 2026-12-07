#!/usr/bin/env Rscript
# Within-genome gBGC test against an LDhelmet rho map (projected to our coords).
# usage: recomb_rho_test.R windows.tsv rho_windows.tsv label
a <- commandArgs(trailingOnly = TRUE)
wf <- a[1]; rf <- a[2]; label <- if (length(a) > 2) a[3] else "rho"
w <- read.delim(wf, header = FALSE, stringsAsFactors = FALSE)
names(w) <- c("seq","start","end","aligned","AT","CG","AG","CT","AC","GT","cpg","cpgAT","cpgCG")
r <- read.delim(rf, header = FALSE, stringsAsFactors = FALSE)
names(r) <- c("seq","start","n","rho","cov")
w$chg <- w$AG + w$CT + w$AC + w$GT
w$con <- w$AT + w$CG
w$cpgfrac <- w$cpg / pmax(1, w$chg + w$con)
w <- w[w$aligned > 20000 & w$con > 100 & w$cpgfrac < 0.20, ]
m <- merge(w, r, by = c("seq","start"))
m$ratio <- m$chg / m$con
m <- m[m$cov > 100000, ]
cat(sprintf("\n=== %s ===\n", label))
cat(sprintf("  joined windows: %d  (rho records per window: median %.0f, coverage median %.1f Mb)\n",
            nrow(m), median(m$n), median(m$cov)/1e6))
ct <- cor.test(m$rho, m$ratio, method = "spearman")
cat(sprintf("  GC-changing/GC-conserving ratio vs rho: rho=%+.3f  p=%.3g\n", ct$estimate, ct$p.value))
ct2 <- cor.test(m$rho, m$chg / (m$chg + m$con), method = "spearman")
cat(sprintf("  GC-changing share vs rho:              rho=%+.3f  p=%.3g\n", ct2$estimate, ct2$p.value))
q <- tapply(m$ratio, cut(m$rho, quantile(m$rho, seq(0,1,0.2)), include.lowest = TRUE,
                         labels = c("q1_low","q2","q3","q4","q5_high")), median)
cat("  median ratio by rho quintile (low to high):\n")
print(round(q, 4))
med <- tapply(m$rho, cut(m$rho, quantile(m$rho, seq(0,1,0.2)), include.lowest = TRUE,
                         labels = c("q1_low","q2","q3","q4","q5_high")), median)
cat("  median rho by quintile:\n")
print(signif(med, 2))
