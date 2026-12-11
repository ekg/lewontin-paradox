#!/usr/bin/env Rscript
# F6b (operator read-through): the within-genome tract test — do the strata
# move together locally, and does the class-mix "gBGC footprint" survive
# GC-content control?
#
# Three species with fine-scale recombination maps joined to swdef
# windowed class counts (finch zf3 = Singhal LDhelmet rho; stickleback
# stick3 = linkage map; chicken ch3 = markers):
#
# (1) BOTH absolute strata rise with recombination, class-blindly:
#     finch partial | GC: pi_ch +0.3243 vs pi_co +0.3240 (identical to
#     three decimals); chicken +0.20/+0.14; stickleback nulls after GC.
#     The local force is linked-selection release, not conversion.
# (2) The single-site gBGC local prediction (pi_ch depletes at high rho)
#     is REJECTED: no species shows local W/S suppression.
# (3) The class-ratio "gBGC footprint" (finch raw -0.20, p=6e-4) is
#     GC-content covariance, not conversion: partial | GC: finch +0.002
#     (p=0.97), stickleback -0.06 (p=0.64), chicken +0.03 (p=0.70).
#     The zebra-finch local footprint cited as engagement evidence in
#     earlier drafts does not survive composition control.
#
# Usage: Rscript analysis/f6b_within_genome_triad.R
for (nm in c("zf3", "stick3", "ch3")) {
  f <- sprintf("results/vgp500/v1/analysis_recomb/swdef/%s_swdef_joined.tsv", nm)
  d <- read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE)
  d <- d[d$aligned > 200000 & d$con > 100 & d$cpgfrac < 0.20 &
         is.finite(d$rate) & d$rate >= 0, ]
  d$pi_ch <- d$chg / d$aligned; d$pi_co <- d$con / d$aligned
  cat(sprintf("\n=== %s (n=%d windows) ===\n", nm, nrow(d)))
  for (yv in c("pi_ch", "pi_co")) {
    ct <- suppressWarnings(cor.test(d[[yv]], d$rate, method = "spearman"))
    cat(sprintf("  %-5s vs rho: raw %+.4f (p=%.3g)", yv, unname(ct$estimate), ct$p.value))
    ry <- rank(d[[yv]]); rr <- rank(d$rate); rg <- rank(d$gcfrac)
    p <- summary(lm(ry ~ rr + rg))$coeff
    cat(sprintf(" | partial-GC %+.4f (p=%.3g)\n", p[2, 1], p[2, 4]))
  }
  ct <- suppressWarnings(cor.test(d$ratio, d$rate, method = "spearman"))
  cat(sprintf("  ratio vs rho: raw %+.4f (p=%.3g)", unname(ct$estimate), ct$p.value))
  rx <- rank(d$ratio)
  p <- summary(lm(rx ~ rr + rg))$coeff
  cat(sprintf(" | partial-GC %+.4f (p=%.3g)\n", p[2, 1], p[2, 4]))
}
