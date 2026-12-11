#!/usr/bin/env Rscript
# (B) Reviewer addendum: the cap-ratio comparison must be done on ONE
# declared set with SPECIES-SPECIFIC nulls, not across sets (the earlier
# 1.04x compared the n~193 census-bearing cap ratio with the n~297
# composition-table median). Also computes the CpG-free cap
# approximation: the legacy all.tsv carries cpg_mismatches per pair;
# CpG-context mismatches are predominantly GC-changing (the C->T
# deamination class), so noncpg_gc_changing ~ gc_changing - cpg_mismatches
# (approximation stated, not exact: the rarer GC-conserving CpG classes
# are also subtracted).
#
# Outputs (stdout + swdef_audit/cap_ratio_null.tsv). INTERPRETATION
# (reviewer, adopted): the cap-RATIO-vs-null quotient is RETIRED as an
# informative quantity — it is max(pi_ch)/max(pi_co), maxima from
# different species (Spea and Electrona), divided by a median null, and
# has no clean composition interpretation. The two informative
# quantities are:
#   - the species-specific FRONTIER ratios (~1.21x their own nulls)
#   - the CpG-free sensitivity (frontier ratios drop 10-26%)
# The cap/null quotient is printed only for the record.
# Usage: Rscript analysis/cap_ratio_null.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

# declared set: the limit-fit set (screened, vertebrate, survey pi, strata, census)
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]
VERT <- c("aves","mammalia","actinopterygii","teleostei","reptilia","amphibia",
          "elasmobranchii","squamata","testudines","chondrostei","holostei",
          "actinopteri","holocephali","myxini","petromyzonti")
ds$k2 <- key_of(ds$species)
lu <- unique(ds[is.finite(n(ds$nc_value)) & tolower(ds$class) %in% VERT &
                is.finite(n(ds$pi_snv)), c("k2","nc_value","class","pi_snv")])
fl <- read.delim("results/vgp500/v1/swdef_audit/species_survey_protocol.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
fl$k2 <- key_of(fl$species); flagmap <- setNames(fl$flag, fl$k2)

# core strata (the limit-fit object)
cp <- read.delim("results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
cp$k2 <- key_of(cp$species)
core <- cp[is.finite(cp$pi_core) & is.finite(cp$ratio_core) & cp$ratio_core > 0,
           c("k2","pi_core","ratio_core")]
core$pi_co <- core$pi_core / (1 + core$ratio_core)
core$pi_ch <- core$pi_core - core$pi_co

set <- merge(core, lu, by = "k2")
set$flag <- flagmap[set$k2]
set <- set[is.na(set$flag) | set$flag != "TRUE", ]
cat(sprintf("declared set (limit-fit set): n = %d species\n", nrow(set)))

# species-specific composition nulls (CpG-excluded approx)
cn <- read.delim("results/vgp500/v1/swdef_audit/composition_nulls_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
cn$k2 <- key_of(cn$species)
set$fnull <- cn$f_gc_changing_cpg_excl_approx[match(set$k2, cn$k2)]
set <- set[is.finite(set$fnull), ]
cat(sprintf("with species-specific nulls: n = %d\n", nrow(set)))

fnull_med <- median(set$fnull)
cat(sprintf("\ndeclared-set median null f_gc_changing (CpG-excl) = %.4f -> null ratio %.2f\n",
            fnull_med, fnull_med / (1 - fnull_med)))

# caps on the declared set
cap_ch <- max(set$pi_ch); cap_co <- max(set$pi_co)
cap_ratio <- cap_ch / cap_co
cat(sprintf("core caps (declared set): pi_ch %.4f  pi_co %.4f  -> cap ratio %.2f\n",
            cap_ch, cap_co, cap_ratio))
cat(sprintf("cap ratio / declared-set null ratio = %.2fx\n",
            cap_ratio / (fnull_med / (1 - fnull_med))))

# per-frontier-species observed vs own null
cat("\nfrontier species: observed class ratio / species-specific null:\n")
fr <- set[order(-set$pi_ch), ][1:10, ]
fr$obs_ratio <- fr$pi_ch / fr$pi_co
fr$null_ratio <- fr$fnull / (1 - fr$fnull)
for (i in seq_len(nrow(fr)))
  cat(sprintf("  %-30s obs %.2f  own-null %.2f  obs/null %.2f\n",
              substr(fr$k2[i], 1, 30), fr$obs_ratio[i], fr$null_ratio[i],
              fr$obs_ratio[i] / fr$null_ratio[i]))
med_excess <- median(fr$obs_ratio / fr$null_ratio)
cat(sprintf("  median obs/null across top-10 = %.2f\n", med_excess))

# CpG-free cap approximation from the legacy all.tsv. The header of this
# file is DRIFT-SCRAMBLED (labels vs data positions disagree); we read by
# DATA position and VERIFY both sum rules per row before use (reviewer
# catch): f6 = aligned, f7 = classified(mismatches), f9 = gc_changing,
# f10 = gc_conserving, f14 = cpg_mismatches, f15-f20 = the six class
# counts (must sum to f7), f21 = f_gc_changing (must equal chg/classified).
a <- read.delim("results/vgp500/v1/variant_classes/all.tsv", sep = "\t",
                quote = "", header = FALSE, stringsAsFactors = FALSE, skip = 1)
safe <- function(v) { v[is.na(v)] <- FALSE; v }
ok1 <- safe(a[[10]] + a[[11]] == a[[7]])                           # ch + co = classified
n6sum <- a[[15]] + a[[16]] + a[[17]] + a[[18]] + a[[19]] + a[[20]]
ok2 <- safe(n6sum == a[[7]])                                       # six counts = classified
ok3 <- safe(abs(a[[21]] - a[[10]] / a[[7]]) < 1e-9)                # f21-layout diagnostic
keep <- ok1 & ok2    # the two authoritative sum rules (as in species_rates_from_counts)
cat(sprintf("sum-rule verification: %d/%d rows pass the two authoritative rules (%d dropped)\n",
            sum(keep), nrow(a), sum(!keep)))
cat(sprintf("f21-layout diagnostic: %d rows have f21 == f10/f7 (the drift is row-eroded, not uniform)\n",
            sum(ok3)))
a <- a[keep, ]
agg <- data.frame(k2 = key_of(a$species), al = a[[6]], ch = a[[10]],
                  co = a[[11]], cpg = a[[14]])
agg <- agg[is.finite(agg$al) & agg$al > 0 & !is.na(agg$k2), ]
spc <- aggregate(cbind(al, ch, co, cpg) ~ k2, agg, sum)
spc$chg_ncp <- (spc$ch - spc$cpg)   # approximation: CpG mm ~ GC-changing
m2 <- merge(core[, c("k2","pi_ch","pi_co")], spc[, c("k2","chg_ncp","co")], by = "k2")
m2 <- merge(m2, set[, c("k2","flag")], by = "k2", all.x = TRUE)
m2 <- m2[is.na(m2$flag) | m2$flag != "TRUE", ]
m2$ratio_ncp <- m2$chg_ncp / m2$co
top <- m2[order(-m2$pi_ch), ][1:10, ]
cat(sprintf("\nCpG-free (approx, sum-rule-verified rows): top-10 by core pi_ch:\n"))
cat("whole-genome CpG-free ratio vs full ratio:\n")
for (i in seq_len(nrow(top)))
  cat(sprintf("  %-30s full %.2f  CpG-free %.2f\n", substr(top$k2[i], 1, 30),
              top$pi_ch[i] / top$pi_co[i], top$ratio_ncp[i]))
out <- data.frame(declared_n = nrow(set), fnull_med = fnull_med,
                  null_ratio = fnull_med / (1 - fnull_med),
                  cap_ch = cap_ch, cap_co = cap_co, cap_ratio = cap_ratio,
                  cap_over_null = cap_ratio / (fnull_med / (1 - fnull_med)),
                  frontier_median_obs_over_null = med_excess)
write.table(out, "results/vgp500/v1/swdef_audit/cap_ratio_null.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nwrote swdef_audit/cap_ratio_null.tsv\n")
