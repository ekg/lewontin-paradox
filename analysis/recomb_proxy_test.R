#!/usr/bin/env Rscript
# Within-genome gBGC test with a map-free recombination proxy.
#
# A published fine-scale map needs liftover from the map's assembly to ours, and
# the maps available to us are blocked (Dryad 401/403) or contig-keyed without
# placement. So this uses two well-established proxies for recombination rate that
# need no map at all:
#   (a) chromosome size -- smaller chromosomes carry more cM/Mb
#   (b) relative position along the chromosome -- ends recombine more than middles
#
# The statistic is the GC-class-changing to GC-class-conserving substitution
# ratio within each 500 kb window, CpG-bearing windows excluded (CpG deamination
# is GC->AT and would swamp the signal).
#
# usage: recomb_proxy_test.R windows.tsv label
a <- commandArgs(trailingOnly = TRUE)
f <- a[1]; label <- if (length(a) > 1) a[2] else basename(f)
w <- read.delim(f, header = FALSE, stringsAsFactors = FALSE)
names(w) <- c("seq","start","end","aligned","AT","CG","AG","CT","AC","GT","cpg","cpgAT","cpgCG")
w$chg   <- w$AG + w$CT + w$AC + w$GT      # GC-class changing
w$con   <- w$AT + w$CG                    # GC-class conserving
w$cpgfrac <- w$cpg / pmax(1, w$chg + w$con)
w <- w[w$aligned > 20000 & w$con > 100 & w$cpgfrac < 0.20, ]
if (nrow(w) < 50) { cat(label, ": too few usable windows (", nrow(w), ")\n", sep=""); quit(status=0) }
w$ratio <- w$chg / w$con
# chromosome size and relative position
chrlen <- tapply(w$end, w$seq, max)
w$chrlen <- chrlen[w$seq]
w$relpos <- w$start / w$chrlen
cat(sprintf("\n=== %s ===\n", label))
cat(sprintf("  usable windows: %d over %d chromosomes\n", nrow(w), length(chrlen)))
r1 <- cor.test(log10(w$chrlen), w$ratio, method="spearman")
cat(sprintf("  ratio vs log chromosome size: rho=%+.3f  p=%.3g\n", r1$estimate, r1$p.value))
r2 <- cor.test(w$relpos, w$ratio, method="spearman")
cat(sprintf("  ratio vs relative position : rho=%+.3f  p=%.3g\n", r2$estimate, r2$p.value))
q <- tapply(w$ratio, cut(w$relpos, breaks=5, labels=c("1_5tel","2","3","4","5_tel")), median)
cat("  median ratio by position quintile (telomere to telomere):\n")
print(round(q, 4))
qq <- tapply(w$ratio, cut(log10(w$chrlen), breaks=4), median)
cat("  median ratio by chromosome-size quartile:\n")
print(round(qq, 4))
