#!/usr/bin/env Rscript
# The census-axis ceiling, estimated as the upper envelope of the survey.
#
# What we look for: the theory (gBGC ceiling mu/(u*delta) under the
# corrected genic normalization (s = 2*u*delta), or any
# compressor of Ne against census) predicts that within-species diversity
# saturates at high census size. On the CENSUS axis the theory's low-N
# limb (slope 1) does not apply — Ne/Nc itself falls with Nc — so the
# identifiable prediction is the asymptote, not the crossover.
#
# Result: the per-bin MAXIMA are flat (0.015-0.019 across the census
# range); the q90 envelope RISES gently (+0.065/decade, p=0.006) — the
# bulk approaches from below (the deficit structure). The corrected
# measured-parameter band, total-pi face [0.0048, 0.0216] central 0.0085 (genic
# normalization). The ceiling holds as a BOUND. It is not thereby
# the compressor of the bulk: across the cloud the GC-changing stratum
# scales like the GC-conserving one (ws_stratified_ceiling.R), so gBGC
# saturation does not hold the average species down. A 3-parameter Hill
# envelope (ceiling, exponent, half-saturation) fit by quantreg::nlrq is
# degenerate on this cloud — the exponent and half-saturation run to
# compensating extremes (b in [0.01, 2e5], K up to 1e36) with collinear
# Hessian — because the data contain no visible bend: the ceiling is
# already reached at the low end. We report the envelope directly:
#
#   (1) binned envelope (q50 / q90 / max per half-decade of census),
#   (2) weighted regression of the bin q90 on log10(census): slope and CI,
#   (3) the envelope top vs the measured-parameter ceiling band
#       [0.0035, 0.0090] (mu/(u*delta) over the refined u,delta grid,
#       W/S central 0.0071 / median diversity share f_ch 0.8347), corrected genic normalization.
#
# Usage: Rscript analysis/envelope_fit.R
suppressPackageStartupMessages({ library(quantreg) })

DS    <- "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
OUT   <- "results/vgp500/v1/swdef_audit/envelope_census.tsv"
BAND_LO <- 0.0048; BAND_HI <- 0.0216; BAND_CENTRAL <- 0.0085
# total-pi face: W/S ceiling [0.004, 0.018] central 0.0071 at mu = 1e-8,
# divided by the MEDIAN diversity share f_ch = 0.8347 (envelope maxima are total-pi).
# NOTE: a constant-share conversion is a comparison on the total face, not a bound;
# shares vary (0.747 for Electrona to 0.839 for Peromyscus).

d <- read.delim(DS, sep = "\t", quote = "", stringsAsFactors = FALSE)
d$nc <- suppressWarnings(as.numeric(d$nc_value))
d$pi <- suppressWarnings(as.numeric(d$pi_snv))
d <- d[is.finite(d$nc) & is.finite(d$pi) & d$nc > 0 & d$pi > 0, ]
d$lnc <- log10(d$nc); d$lpi <- log10(d$pi)

# ---- (1) binned envelope, half-decade bins, n>=4 ----
br  <- cut(d$lnc, breaks = seq(floor(min(d$lnc)), ceiling(max(d$lnc)) + 0.5, 0.5))
mid <- tapply(d$lnc, br, mean)
env <- do.call(rbind, lapply(names(mid), function(b) {
  v <- d$lpi[br == b]
  if (length(v) < 4) return(NULL)
  data.frame(lnc_mid = mid[[b]], n = length(v),
             q50 = quantile(v, 0.5), q90 = quantile(v, 0.9), mx = max(v))
}))
write.table(env, OUT, sep = "\t", row.names = FALSE, quote = FALSE)

# ---- (2) is the envelope flat? weighted slope of q90 on lnc ----
w <- env$n
fit <- lm(q90 ~ lnc_mid, data = env, weights = w)
s  <- summary(fit)
cat("=== census-axis upper envelope ===\n")
cat(sprintf("bins with n>=4: %d, covering census 10^%.1f to 10^%.1f\n",
            nrow(env), min(env$lnc_mid), max(env$lnc_mid)))
cat(sprintf("envelope q90 slope: %+.4f per census decade (95%% CI %+.4f to %+.4f), p = %.2e\n",
            coef(s)[2, 1], coef(s)[2, 1] - 1.96 * coef(s)[2, 2],
            coef(s)[2, 1] + 1.96 * coef(s)[2, 2], coef(s)[2, 4]))
cat("NOTE: the per-bin MAXIMA are flat (0.015-0.019 across the census range);\n")
cat("the q90 envelope RISES gently (the bulk approaches from below — the deficit\n")
cat("structure). State both; do not call the envelope 'flat' without the q90 caveat.\n")
cat(sprintf("envelope q90 total rise across sampled range: %.2f log units\n",
            max(env$q90) - min(env$q90)))
cat(sprintf("max observed pi anywhere: %.4f (log10 %.2f)\n\n", 10^max(d$lpi), max(d$lpi)))

# ---- (3) envelope top vs measured-parameter ceiling band ----
top <- 10^max(env$q90)
cat(sprintf("measured-parameter ceiling band: [%.4f, %.4f] central %.4f\n", BAND_LO, BAND_HI, BAND_CENTRAL))
cat(sprintf("envelope top (bin q90 max): %.4f -> %s band [%.4f, %.4f]\n",
            top, ifelse(top >= BAND_LO && top <= BAND_HI, "INSIDE", "outside"), BAND_LO, BAND_HI))
cat(sprintf("per-bin maxima range: %.4f to %.4f\n", 10^min(env$mx), 10^max(env$mx)))
cat(sprintf("\nwrote %s\n", OUT))

# ---- non-identifiability note (kept for the record) ----
# A 3-parameter Hill (C, b, K) fit via quantreg::nlrq at tau in {0.5,0.8,0.9}
# is degenerate on this cloud: b ranges over [0.01, 2e5] with collinear
# Hessian warnings, K up to 1e36. No bend in the data to identify the
# half-saturation. Do not fit a crossover on the census axis.
