#!/usr/bin/env Rscript
# (5b) Reviewer memo: the within-individual survey pi vs published population
# pi concordance carries a factor-~2 estimand/calibration uncertainty
# (AUDIT.md: median ratio 1.93, 6/19 within 0.7-1.5x, on the pre-swdef
# backbone). This belongs in the HEIGHT BUDGET, not just QC: if the survey
# systematically over-estimates pi relative to population-based published
# values, the cap and the pile scale down by the same factor, which may
# reconcile the cap with the corrected measured-parameter ceiling
# mu/(u*delta) = 0.0071 at mu = 1e-8 (u = 7.875e-6 midpoint, delta = 0.178).
#
# Method: recompute the survey/published ratio on the CURRENT swdef
# backbone (the audit's pi_def is pre-swdef), flag captive/inbred-likely
# samples, and report the height budget: the cap and pile under the
# wild-only calibration factor.
#
# Sources: swdef_audit/concordance_audit.tsv (pi_pub per species),
#          dataset (current pi_snv), known captive/domestic flags.
# Output: swdef_audit/height_concordance.tsv
# Usage: Rscript analysis/height_concordance_sensitivity.R
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

ca <- read.delim("results/vgp500/v1/swdef_audit/concordance_audit.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]
ds$k2 <- key_of(ds$species)

ca$k2 <- key_of(ca$species)
m <- merge(ca[, c("k2", "pi_pub")], ds[, c("k2", "pi_snv")], by = "k2")
m$pi_pub <- n(m$pi_pub); m$pi_snv <- n(m$pi_snv)
m <- m[is.finite(m$pi_pub) & m$pi_pub > 0 & is.finite(m$pi_snv) & m$pi_snv > 0, ]
m$r <- m$pi_snv / m$pi_pub

# captive / domestic / inbred-likely flags (VGP reference individuals and
# long-domesticated model organisms; the audit itself flags zebra finch
# wild-vs-lab)
CAPTIVE <- c("taeniopygia_guttata",   # zebra finch: VGP ref individual lab-bred
             "gallus_gallus",         # chicken: domesticated
             "mus_musculus",         # lab strain if reference
             "danio_rerio")          # zebrafish: captive breeding lines
m$captive <- m$k2 %in% CAPTIVE

cat(sprintf("concordance on the CURRENT swdef backbone: n = %d species with published pi\n", nrow(m)))
cat(sprintf("  survey/published ratio: median %.2f, IQR [%.2f, %.2f], range [%.2f, %.2f]\n",
    median(m$r), quantile(m$r, .25), quantile(m$r, .75), min(m$r), max(m$r)))
w <- m[!m$captive, ]
cat(sprintf("  WILD-ONLY (captive/domestic excluded, n = %d): median %.2f, IQR [%.2f, %.2f]\n",
    nrow(w), median(w$r), quantile(w$r, .25), quantile(w$r, .75)))
cat(sprintf("  within 0.7-1.5x: %d/%d overall; %d/%d wild-only\n",
    sum(m$r >= 0.7 & m$r <= 1.5), nrow(m),
    sum(w$r >= 0.7 & w$r <= 1.5), nrow(w)))
cat("\n  flagged captive/domestic rows:\n")
if (any(m$captive)) print(m[m$captive, c("k2", "pi_snv", "pi_pub", "r")], row.names = FALSE)

# the height budget: cap and pile under the wild-only calibration
r_wild <- median(w$r)
cap_ch <- 0.0127; pile <- 0.0049; ceiling_meas <- 0.0071
cat(sprintf("\n=== height budget under the wild-only calibration factor r = %.2f ===\n", r_wild))
cat(sprintf("  core cap_ch 0.0127 -> calibrated %.4f  (vs corrected measured ceiling 0.0071)\n",
    cap_ch / r_wild))
cat(sprintf("  survey pile median 0.0049 -> calibrated %.4f\n", pile / r_wild))
cat(sprintf("  reconciliation: calibrated cap is %.2fx the measured ceiling\n",
    (cap_ch / r_wild) / ceiling_meas))
cat("  CAVEAT: the published values are themselves methodologically heterogeneous\n")
cat("  (allozyme-era, LD-filtered, different windowing); the ratio is a calibration\n")
cat("  BUDGET item, not a correction. The direction: if the survey over-estimates,\n")
cat("  the true cap sits lower — toward the measured-parameter ceiling.\n")
write.table(m[, c("k2", "pi_snv", "pi_pub", "r", "captive")],
            "results/vgp500/v1/swdef_audit/height_concordance.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nwrote swdef_audit/height_concordance.tsv\n")

# ---- (R6) concordance-subset plateau/cap for the height budget ----
cp <- read.delim("results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
cp$k2 <- key_of(cp$species)
core <- cp[is.finite(cp$pi_core) & is.finite(cp$ratio_core) & cp$ratio_core > 0,
           c("k2","pi_core","ratio_core")]
core$pi_co <- core$pi_core / (1 + core$ratio_core)
core$pi_ch <- core$pi_core - core$pi_co
mm <- merge(height_concordance <- read.delim(
  "results/vgp500/v1/swdef_audit/height_concordance.tsv", sep="\t", stringsAsFactors=FALSE
)[, c("k2","r","captive")], core, by = "k2")
cat(sprintf("\n(R6) concordance subset with core strata: n = %d (wild-only %d)\n",
    nrow(mm), sum(!mm$captive)))
w6 <- mm[!mm$captive, ]
cat(sprintf("  wild-only: core pi_ch max %.4f | median core pi_total %.4f | median ratio %.2f\n",
    max(w6$pi_ch), median(w6$pi_core), median(w6$r)))
cat("  NOTE: the subset contains NO frontier species (published-pi species are\n")
cat("  moderate-diversity), so the frontier height cannot be directly checked\n")
cat("  by concordance; the factor (~1.4) enters the budget with this limitation.\n")
