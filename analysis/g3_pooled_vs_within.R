#!/usr/bin/env Rscript
# G3 (operator read-through 2): pooled vs within-chromosome, both
# GC-adjusted, side by side — before interpreting the within-genome triad.
#
# Concern: the pooled finch partials (pi_ch +0.24 / pi_co +0.22 | GC) could
# be chromosome-composition artifacts (bird micro- vs macro-chromosomes
# differ systematically in recombination and diversity). The
# within-chromosome version centers both variables per contig before the
# rank partial, removing all between-chromosome structure.
#
# Inputs (committed, named by this script — rerunnable on identical
# windows): results/vgp500/v1/analysis_recomb/swdef/{zf3,stick3,ch3}_swdef_joined.tsv
# Output: results/vgp500/v1/analysis_recomb/swdef/g3_pooled_vs_within.tsv
# Usage: Rscript analysis/g3_pooled_vs_within.R
out <- data.frame()
for (nm in c("zf3", "stick3", "ch3")) {
  f <- sprintf("results/vgp500/v1/analysis_recomb/swdef/%s_swdef_joined.tsv", nm)
  d <- read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE)
  d <- d[d$aligned > 200000 & d$con > 100 & d$cpgfrac < 0.20 &
         is.finite(d$rate) & d$rate >= 0, ]
  d$pi_ch <- d$chg / d$aligned; d$pi_co <- d$con / d$aligned
  cat(sprintf("\n=== %s (n=%d windows, %d contigs) ===\n",
              nm, nrow(d), length(unique(d$seq))))
  for (yv in c("pi_ch", "pi_co", "ratio")) {
    # pooled, GC-adjusted (rank partial)
    ry <- rank(d[[yv]]); rr <- rank(d$rate); rg <- rank(d$gcfrac)
    p_pool <- summary(lm(ry ~ rr + rg))$coeff
    # within-chromosome: center each variable per contig, then rank partial
    ctr <- function(v) v - ave(v, d$seq)
    d$.y <- ctr(d[[yv]]); d$.r <- ctr(d$rate); d$.g <- ctr(d$gcfrac)
    ok <- d$.r != 0  # windows on contigs with zero rate-range contribute nothing
    ry2 <- rank(d$.y[ok]); rr2 <- rank(d$.r[ok]); rg2 <- rank(d$.g[ok])
    p_within <- summary(lm(ry2 ~ rr2 + rg2))$coeff
    cat(sprintf("  %-6s pooled|GC  %+.4f (p=%.3g)   within-chr|GC  %+.4f (p=%.3g)\n",
                yv, p_pool[2, 1], p_pool[2, 4], p_within[2, 1], p_within[2, 4]))
    out <- rbind(out, data.frame(species = nm, response = yv,
      n_windows = nrow(d), n_contigs = length(unique(d$seq)),
      pooled_slope = p_pool[2, 1], pooled_p = p_pool[2, 4],
      within_slope = p_within[2, 1], within_p = p_within[2, 4]))
  }
}
write.table(out, "results/vgp500/v1/analysis_recomb/swdef/g3_pooled_vs_within.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nwrote results/vgp500/v1/analysis_recomb/swdef/g3_pooled_vs_within.tsv\n")
