#!/usr/bin/env Rscript
# Within-genome recombination test, parameterized.
# usage: within_genome_test.R <windows.agg.tsv> <rates.tsv> <gc.tsv> <rate-col-name> <label> <out_prefix>
# windows: seq start end aligned AT CG AG CT AC GT cpg cpgAT cpgCG   (aggregate_windows.awk output)
# rates:   seq start n <...> <rate-col-name> ... (col 4+; rate col by name after read)
# gc:      seq win_start gc_count at_count gcfrac  (win_gc.awk output)
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 6)
wf <- a[1]; rf <- a[2]; gf <- a[3]; rci <- as.integer(a[4]); label <- a[5]; pre <- a[6]
suppressWarnings(suppressMessages({
  w <- read.delim(wf, header = FALSE, stringsAsFactors = FALSE)
  r <- read.delim(rf, header = FALSE, stringsAsFactors = FALSE)
  g <- read.delim(gf, header = FALSE, stringsAsFactors = FALSE)
}))
names(w) <- c("seq","start","end","aligned","AT","CG","AG","CT","AC","GT","cpg","cpgAT","cpgCG")
names(g) <- c("seq","start","gc","at","gcfrac")
w$chg <- w$AG + w$CT + w$AC + w$GT
w$con <- w$AT + w$CG
w$cpgfrac <- w$cpg / pmax(1, w$chg + w$con)
w <- w[w$aligned > 200000 & w$con > 100 & w$cpgfrac < 0.20, ]
# rates: cols are seq/start/n/...; rate column given by INDEX (arg 4)
names(r)[1:3] <- c("seq", "start", "n")
names(r)[rci] <- "rate"
if (ncol(r) < 4) stop("rates file too narrow")
m <- merge(merge(w, r[, c("seq","start","rate","n")], by = c("seq","start")), g[, c("seq","start","gcfrac")], by = c("seq","start"))
m <- m[!is.na(m$rate) & m$rate >= 0, ]
if ("n" %in% names(m) && sum(m$n > 0) > 0) m <- m[m$n >= 5, ]
m$ratio <- m$chg / m$con
part_spearman <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z)
  ex <- residuals(lm(rx ~ rz)); ey <- residuals(lm(ry ~ rz))
  ct <- cor.test(ex, ey)
  c(rho = unname(ct$estimate), p = ct$p.value)
}
cat(sprintf("\n=== %s ===\n", label))
cat(sprintf("windows joined: %d over %d contigs\n", nrow(m), length(unique(m$seq))))
ct <- suppressWarnings(cor.test(m$rate, m$ratio, method = "spearman"))
cat(sprintf("pooled:                rho = %+.4f  p = %.3g\n", ct$estimate, ct$p.value))
m2 <- do.call(rbind, lapply(split(m, m$seq), function(d) if (nrow(d) >= 5) d))
if (nrow(m2) > 0 && length(unique(m2$seq)) >= 2) {
  dr <- m2$rate - ave(m2$rate, m2$seq, FUN = median)
  da <- m2$ratio - ave(m2$ratio, m2$seq, FUN = median)
  dg <- m2$gcfrac - ave(m2$gcfrac, m2$seq, FUN = median)
  ct2 <- suppressWarnings(cor.test(dr, da, method = "spearman"))
  cat(sprintf("within-contig centered: rho = %+.4f  p = %.3g  (n=%d, %d contigs)\n",
      ct2$estimate, ct2$p.value, nrow(m2), length(unique(m2$seq))))
  pp <- part_spearman(dr, da, dg)
  cat(sprintf("centered, partial | GC: rho = %+.4f  p = %.3g\n", pp[1], pp[2]))
}
write.table(m, paste0(pre, "_joined.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("joined table: %s_joined.tsv\n", pre))
