#!/usr/bin/env Rscript
# The limit fit: barely-encompassing ceilings per stratum, and the u*d space
# they imply. This is the operator-directed centerpiece analysis.
#
# Logic (two-cap model, theory-native quantities):
#   - The gBGC ceiling from the Lean derivation applies to the GC-changing
#     stratum:  pi_ch <= mu/(u*delta) (corrected genic normalization;
#     the genic coefficient is 2*u*delta).  The class-blind compressor caps
#     what pi_co can add on top.  Total:  pi_total <= cap_ch + cap_co.
#   - A limit is a bound, not a mean: species experience selection, so no
#     species sits AT the limit; the limit barely ENCOMPASSES the cloud.
#     We estimate each cap as the observed stratum envelope (max, with the
#     q99/q99.5 profile showing how "barely" it encompasses), and the
#     approach profile (distance below cap) shows the selection gap.
#   - Inversion:  u*delta = mu / cap_ch  for the mu grid {5e-9, 1e-8, 2e-8}
#     (same grid as fig16). The implied (u, delta) is a one-parameter family
#     (curve in (u, delta) space); we report the product and the locus.
#
# Inputs:
#   results/vgp500/v1/variant_classes/species_rates_from_counts.tsv  (authoritative per-species
#     pi_ch/pi_co recomputed from counts in all.tsv after header-drift decode)
#   dataset nc_value, class; screen flags from swdef_audit/species_survey_protocol.tsv
# Output:
#   results/vgp500/v1/swdef_audit/limit_fit.tsv        (caps + approach)
#   results/vgp500/v1/swdef_audit/udelta_space.tsv     (implied u*delta per mu, cap definition)
# Usage: Rscript analysis/limit_fit.R

DS    <- "results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv"
RATES <- "results/vgp500/v1/variant_classes/species_rates_from_counts.tsv"
FLAGS <- "results/vgp500/v1/swdef_audit/species_survey_protocol.tsv"
COMP  <- "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"
# CORE strata (junk excluded by the two-compartment partition): the limit,
# caps, and deficit are defined on pi_ch_core/pi_co_core. Whole-genome
# strata (RATES) are kept only as a printed sensitivity; whole-genome
# sums are junk-inflated for retained-haplotig species (e.g. great white
# 0.0956, mouse 0.0465) whose CORE strata are normal.
MU_GRID <- c(5e-9, 1e-8, 2e-8)
BAND_LO <- 0.004; BAND_HI <- 0.018; BAND_CENTRAL <- 0.0071
MEASURED_U <- 7.875e-6; MEASURED_DELTA <- 0.178
# u: midpoint of the cited estimates (7.0, 8.75e-6); delta: measured central;
# u*delta = 1.40e-6 -> ceiling central mu/(u*delta) = 0.0071 at mu = 1e-8.
# Full range from the u and delta endpoints: [0.004, 0.018].

n <- function(x) suppressWarnings(as.numeric(x))

d  <- read.delim(DS, sep = "\t", quote = "", stringsAsFactors = FALSE)
r  <- read.delim(RATES, sep = "\t", quote = "", stringsAsFactors = FALSE)
fl <- read.delim(FLAGS, sep = "\t", quote = "", stringsAsFactors = FALSE)
cp <- read.delim(COMP,  sep = "\t", quote = "", stringsAsFactors = FALSE)
d  <- d[d$species != "?", ]
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")
r$k2  <- key_of(r$species)
d$k2  <- key_of(d$species)
fl$k2 <- key_of(fl$species)

cp$k2 <- key_of(cp$species)
cpc <- cp[is.finite(cp$pi_core) & is.finite(cp$ratio_core) & cp$ratio_core > 0,
          c("k2","pi_core","ratio_core")]
cpc$pi_co <- cpc$pi_core / (1 + cpc$ratio_core)
cpc$pi_ch <- cpc$pi_core - cpc$pi_co
r <- merge(cpc[, c("k2","pi_ch","pi_co")], r[, c("k2","n_pairs")], by = "k2")
m <- merge(r, unique(d[is.finite(n(d$nc_value)), c("k2","nc_value","class")]), by = "k2")
m$flag <- fl$flag[match(m$k2, fl$k2)]
m$pi_total <- m$pi_ch + m$pi_co
m$nc <- n(m$nc_value)
m <- m[is.finite(m$nc) & m$nc > 0, ]
cat("species with strata + census:", nrow(m), "\n")
cat("screen-flagged among them:", sum(m$flag == 1, na.rm = TRUE), "\n\n")

caps <- function(x) { q <- unname(quantile(x, c(.995, .99, .95)))
  c(max = max(x), q995 = q[1], q99 = q[2], q95 = q[3]) }

# ---- (1) caps, barely-encompassing, per stratum (screened set: flag != 1) ----
scr <- m[is.na(m$flag) | m$flag != "TRUE", ]
spmap <- setNames(d$species, d$k2)
scr$species <- spmap[scr$k2]

# ---- (0) PRE-DECLARED TOLERANCE (operator call, 2025-02): ZERO exclusions
# from the screened set; the limit drawn as tight as possible while
# overlapping at most 1-2% of ALL species (screened + flagged). Frozen
# before the final fit is reported anywhere.
L_TOT <- 0.0165
stopifnot(sum(scr$pi_total > L_TOT) == 0)               # zero exclusions, census-bearing screened set
stopifnot(sum(m$pi_total > L_TOT) / nrow(m) <= 0.02)     # <=2% overlap, all screened-with-census
cat(sprintf("PRE-DECLARED CORE LIMIT L = %.4f: %d census-bearing screened species above (must be 0); %.1f%% of all %d overlap (must be <=2%%)\n\n",
    L_TOT, sum(scr$pi_total > L_TOT), 100 * sum(m$pi_total > L_TOT) / nrow(m), nrow(m)))
cap_ch  <- caps(scr$pi_ch);  cap_co <- caps(scr$pi_co)
cap_tot <- caps(scr$pi_total)
cat("=== barely-encompassing caps (screened n =", nrow(scr), ") ===\n")
cat(sprintf("pi_ch  : max %.4f  q99.5 %.4f  q99 %.4f  q95 %.4f\n",
    cap_ch[["max"]], cap_ch[["q995"]], cap_ch[["q99"]], cap_ch[["q95"]]))
cat(sprintf("pi_co  : max %.4f  q99.5 %.4f  q99 %.4f  q95 %.4f\n",
    cap_co[["max"]], cap_co[["q995"]], cap_co[["q99"]], cap_co[["q95"]]))
cat(sprintf("pi_tot : max %.4f  q99.5 %.4f  q99 %.4f  q95 %.4f\n",
    cap_tot[["max"]], cap_tot[["q995"]], cap_tot[["q99"]], cap_tot[["q95"]]))
cat("\nwho touches the caps (top 6 by pi_ch, screened):\n")
top <- head(scr[order(-scr$pi_ch), c("species","class","nc","pi_ch","pi_co","pi_total")], 6)
print(top, row.names = FALSE, digits = 3)

# ---- (2) approach profile: how close does the cloud get? ----
prof <- function(x, cap) c(`within 10%` = mean(x > 0.90 * cap),
                           `within 25%` = mean(x > 0.75 * cap),
                           `within 50%` = mean(x > 0.50 * cap))
cat("\n=== approach profile (fraction of species within X of the cap) ===\n")
cat("pi_ch  :", sprintf("%s %.3f", names(prof(scr$pi_ch, cap_ch["max"])), prof(scr$pi_ch, cap_ch["max"])), "\n")
cat("pi_tot :", sprintf("%s %.3f", names(prof(scr$pi_total, cap_tot["max"])), prof(scr$pi_total, cap_tot["max"])), "\n")

# ---- (3) low-Nc envelope shape after screening: knee vs flat ----
cat("\n=== low-Nc envelope after screening (per half-decade max pi_ch) ===\n")
scr$lnc <- log10(scr$nc)
br <- cut(scr$lnc, breaks = seq(1, 9, 1))
for (b in levels(br)) {
  v <- scr$pi_ch[which(br == b)]
  if (length(v) >= 3) cat(sprintf("  Nc 10^%s : n=%2d  max pi_ch %.4f\n",
      gsub("[\\[\\]()]", "", b), length(v), max(v)))
}

# ---- (4) u*delta inversion: the space the data allow ----
out <- do.call(rbind, lapply(MU_GRID, function(mu) {
  data.frame(mu = mu,
             udelta_from_max   = mu / cap_ch[["max"]],
             udelta_from_q99.5 = mu / cap_ch[["q995"]])
}))
cat("\n=== u*delta implied by the pi_ch cap ===\n")
print(out, row.names = FALSE, digits = 3)
cat(sprintf("\nmeasured-parameter central: u*delta = %.2e (u=%.3e, delta=%.3f)\n",
    MEASURED_U * MEASURED_DELTA, MEASURED_U, MEASURED_DELTA))
cat(sprintf("measured band [%.4f, %.4f]: implied u*delta %.2e to %.2e\n",
    BAND_LO, BAND_HI, 1e-8 / BAND_HI, 1e-8 / BAND_LO))
write.table(out, "results/vgp500/v1/swdef_audit/udelta_space.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
# ---- (5) clade-wise caps and u*delta variation [B5] ----
cat("\n=== clade-wise caps (screened, n>=25) and implied u*delta at mu=1e-8 ===\n")
cl_of <- function(cc) {
  cc <- tolower(cc)
  if (cc %in% c("actinopterygii","teleostei","elasmobranchii","chondrichthyes","chondrostei","holostei","actinopteri")) "fish"
  else if (cc == "mammalia") "mammalia"
  else if (cc == "aves") "aves"
  else "other" }
scr$clade5 <- vapply(scr$class, cl_of, "")
cl_out <- do.call(rbind, lapply(c("fish","mammalia","aves"), function(cl) {
  s <- scr[scr$clade5 == cl, ]
  if (nrow(s) < 25) return(NULL)
  cc <- caps(s$pi_ch); tc <- caps(s$pi_total)
  data.frame(clade = cl, n = nrow(s), cap_ch = cc[["max"]], cap_tot = tc[["max"]],
             udelta_mu1e8 = 1e-8 / cc[["max"]])
}))
if (!is.null(cl_out)) {
  print(cl_out, row.names = FALSE, digits = 3)
  write.table(cl_out, "results/vgp500/v1/swdef_audit/limit_fit_clades.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("wrote limit_fit_clades.tsv\n")
}

# ---- (6) THE DEFICIT METRIC: how far below the plateau is each species? ----
# deficit D = -log10(pi_total / L) in log units (0 = at the plateau); the
# census-neutrality deficit Dc = -log10(pi_total / (4*Nc*mu)) (0 = Ne = Nc).
# Selection + demography + structure + census error all contribute (the
# Charlesworth & Jensen catalog); mu-variation is checked via the Rgc-style
# sensitivity in sign_structure.R.
cat("\n=== the neutrality-deficit metric (screened set) ===\n")
scr$deficit <- -log10(scr$pi_total / L_TOT)
scr$realized_frac <- scr$pi_total / L_TOT
ord <- order(-scr$realized_frac)
top <- head(scr[ord, c("species","class","nc","pi_total","realized_frac","deficit")], 10)
cat("closest to the plateau (realized fraction of the limit):\n"); print(top, row.names = FALSE, digits = 3)
cat(sprintf("\ndeficit distribution (log units below L): median %.2f, q25 %.2f, q75 %.2f, max %.2f\n",
    median(scr$deficit), quantile(scr$deficit, .25), quantile(scr$deficit, .75), max(scr$deficit)))
cat(sprintf("within 10%% of the plateau: %d species; within 25%%: %d; within 50%%: %d (of %d)\n",
    sum(scr$realized_frac > 0.9), sum(scr$realized_frac > 0.75), sum(scr$realized_frac > 0.5), nrow(scr)))
# quick correlates (rank-based; PGLS versions in the figure script)
for (v in c("nc")) {
  r <- cor(scr$deficit, log10(scr[[v]]), method = "spearman", use = "complete.obs")
  cat(sprintf("spearman(deficit, log10 %s) = %.3f\n", v, r))
}
def_out <- scr[ord, c("k2","species","class","nc","pi_total","realized_frac","deficit")]
write.table(def_out, "results/vgp500/v1/swdef_audit/deficit_ranking.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote deficit_ranking.tsv\n")

caps_out <- data.frame(stratum = c("pi_ch","pi_co","pi_total"),
                       max = c(cap_ch[["max"]], cap_co[["max"]], cap_tot[["max"]]),
                       q995 = c(cap_ch[["q995"]], cap_co[["q995"]], cap_tot[["q995"]]),
                       q99  = c(cap_ch[["q99"]], cap_co[["q99"]], cap_tot[["q99"]]),
                       n = nrow(scr))
write.table(caps_out, "results/vgp500/v1/swdef_audit/limit_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nwrote limit_fit.tsv, udelta_space.tsv\n")
