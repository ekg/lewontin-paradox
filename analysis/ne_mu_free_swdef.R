#!/usr/bin/env Rscript
# Stage 2: replace the placeholder mu with a divergence-anchored Ne proxy.
#
# pi_gc/(4*mu) uses a constant mu=1e-8. That is a fixed divisor, so it cannot
# bias a log-scale slope -- UNLESS mu itself varies with Ne across species, which
# it does (faster life histories have both larger mu and smaller Ne). To check
# whether the result depends on that assumption, this computes
#
#     R_gc = pi_gc / d_gc
#
# where d_gc is the GC-conserving DIVERGENCE rate to the outgroup, measured on
# the same site classes. Since pi = 4*Ne*mu and d = 2*mu*t_div,
# R_gc = 2*Ne/t_div: a dimensionless proxy that divides out mu at the cost of
# carrying divergence time. It is not absolute Ne; it is a sensitivity check on
# whether mutation-rate variation drives the association.
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))

ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t")
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep="\t")
cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv",
                  sep="\t", stringsAsFactors = FALSE)
key_of <- function(s){w<-strsplit(tolower(gsub("[()]","",s)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_")}

# GC-conserving divergence rate = everything that is not GC-changing
d <- data.frame(key = dv$key,
                d_gc = (n(dv$mismatches) - n(dv$gc_up) - n(dv$gc_down)) / n(dv$target_cols),
                asym = n(dv$asym_noncpg))
d <- merge(d, ne[, c("key","pi_gc")], by = "key")
d <- d[is.finite(d$d_gc) & d$d_gc > 0 & is.finite(d$pi_gc) & d$pi_gc > 0, ]
d$R_gc <- d$pi_gc / d$d_gc
d$Ne_const <- d$pi_gc / (4 * 1e-8)

pool <- function(cl) {
  cl <- tolower(cl)
  ifelse(cl %in% c("actinopterygii","teleostei","chondrostei","holostei","actinopteri"),
    "fish",
    ifelse(cl %in% c("reptilia","squamata","testudines"), "reptilia", cl))
}
d$clade <- pool(cls$class[match(d$key, vapply(cls$species, key_of, ""))])
d <- d[!is.na(d$clade) & is.finite(d$asym) & d$R_gc > 0, ]

cat(sprintf("species: %d\n", nrow(d)))
cat(sprintf("cor(log mu_proxy, log pi_gc) = %+.3f\n",
            cor(log10(d$d_gc), log10(d$pi_gc), method = "spearman")))
cat("  (if this is strongly positive, the Ne proxy is nearly constant -> no power)\n\n")

tre <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
res <- data.frame()
for (g in c("fish","mammalia","aves","amphibia","reptilia")) {
  s <- d[d$clade == g, ]
  s <- s[s$key %in% tre$tip.label, ]; s <- s[!duplicated(s$key), ]
  if (nrow(s) < 15) next
  tr <- drop.tip(tre, setdiff(tre$tip.label, s$key)); o <- match(tr$tip.label, s$key)
  m <- lm(pic(s$asym[o], tr) ~ pic(log10(s$R_gc)[o], tr) + 0)
  cf <- summary(m)$coefficients
  mc <- lm(pic(s$asym[o], tr) ~ pic(log10(s$Ne_const)[o], tr) + 0)
  cfc <- summary(mc)$coefficients
  res <- rbind(res, data.frame(clade = g, n = nrow(s),
    pgls_Rgc_slope = signif(cf[1,1],4), pgls_Rgc_p = signif(cf[1,4],3),
    pgls_constMu_slope = signif(cfc[1,1],4), pgls_constMu_p = signif(cfc[1,4],3)))
}
print(res, row.names = FALSE)
write.table(res, "results/vgp500/v1/analysis_ne/mu_free_swdef.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
