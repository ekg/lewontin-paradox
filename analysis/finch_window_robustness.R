#!/usr/bin/env Rscript
# (E) Reviewer item: window-size robustness of the within-genome triad.
# The rank-based statistics (Spearman / rank partials) are invariant to
# monotone transforms of rho BY CONSTRUCTION; the testable axis is window
# scale. The rho liftovers are binned at 3 Mb (the raw 802 MB LDhelmet map
# is the blocked Dryad download), so the available check is 2x COARSENING
# (adjacent 3-Mb bins paired into 6-Mb windows; rho length-weighted).
#
# Result: the finch within-chromosome GC-adjusted ratio-vs-rho footprint
# SURVIVES coarsening and strengthens (3 Mb: -0.229, p=4.3e-4; 6 Mb:
# -0.360, p=1.3e-4); stickleback and chicken remain null. Finer windows
# are blocked on the raw map (noted as an open robustness axis).
#
# Usage: Rscript analysis/finch_window_robustness.R
# (E) finch robustness: 2x window coarsening (6 Mb) of the within-chr GC-adjusted
# ratio-vs-rho test; rank-based stats are transform-invariant by construction.
for (nm in c("zf3", "stick3", "ch3")) {
  f <- sprintf("results/vgp500/v1/analysis_recomb/swdef/%s_swdef_joined.tsv", nm)
  d <- read.delim(f, sep="\t", quote="", stringsAsFactors=FALSE)
  d <- d[d$aligned > 200000 & d$con > 100 & d$cpgfrac < 0.20 & is.finite(d$rate) & d$rate >= 0, ]
  # pair adjacent 3-Mb windows within contig by start order
  d <- d[order(d$seq, d$start), ]
  d$grp <- ave(d$start, d$seq, FUN = function(x) (seq_along(x) + 1) %/% 2)
  agg <- aggregate(cbind(aligned, AT, CG, AG, CT, AC, GT, chg, con) ~ seq + grp, d, sum)
  # rho: length-weighted mean over the paired bins (weight = n sites)
  dn <- aggregate(cbind(rate, n) ~ seq + grp, d, function(x) x[1]) # placeholder replaced below
  rw <- aggregate(d$rate * d$n, list(d$seq, d$grp), sum); nw <- aggregate(d$n, list(d$seq, d$grp), sum)
  agg$rate <- rw[[3]] / nw[[3]]
  agg$gcfrac <- aggregate(d$gcfrac * d$aligned, list(d$seq, d$grp), sum)[[3]] /
                aggregate(d$aligned, list(d$seq, d$grp), sum)[[3]]
  agg$ratio <- agg$chg / agg$con
  # within-chromosome centered, GC-adjusted rank partial
  ctr <- function(v, g) v - ave(v, g)
  .y <- ctr(agg$ratio, agg$seq); .r <- ctr(agg$rate, agg$seq); .g <- ctr(agg$gcfrac, agg$seq)
  ok <- .r != 0
  p <- summary(lm(rank(.y[ok]) ~ rank(.r[ok]) + rank(.g[ok])))$coeff
  cat(sprintf("%s 6-Mb windows: n=%d  within-chr GC-adj ratio~rho slope %+.4f (p=%.4g)\n",
              nm, sum(ok), p[2,1], p[2,4]))
}
