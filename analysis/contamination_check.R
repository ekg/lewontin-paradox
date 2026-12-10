#!/usr/bin/env Rscript
# Polymorphism-contamination check for the substitution-level gBGC signal.
#
# Concern (Charlesworth & Jensen 2022, via review): the divergence pipeline
# (analysis/run_divergence.sh) counts differences between a single-haplotype
# query and an outgroup. Heterozygous sites of the study individual enter as
# terminal-branch "substitutions" whenever the reference haplotype carries the
# non-outgroup allele; gBGC raises the frequency of W->S favoured alleles, so
# high-diversity species get asym biased UP -- exactly the fish direction.
#
# Method (cheap, decisive, no pipeline re-run): contamination asym is bounded
# above by (pi_survey/2) / (D * f_classifiable) -- every heterozygous site
# maximally W->S-skewed in the reference haplotype (D = divergence density,
# 0.8 = GC-classifiable fraction). The REALISTIC contamination multiplies the
# bound by each species' MEASURED polymorphism skew: observed f_gc_changing
# minus the composition null (composition_nulls_swdef.tsv). If realistic
# contamination is a small share of observed asym, the signal cannot be an
# artifact of within-individual polymorphism.
#
# Verdict (2025-02, swdef data): median share 4.0%, worst species 6.7%
# (gadus_morhua); Sardina (the worst case under the maximal bound) 3.8%.
# The fish substitution-level gBGC signal is not a polymorphism artifact.
# Raw-OLS sensitivity: asym ~ log10 Ne_gc slope -0.082 (p=0.12) raw vs
# -0.088 (p=0.098) contamination-subtracted, n=33 (subset with nulls).
#
# Usage: Rscript analysis/contamination_check.R
n <- function(x) suppressWarnings(as.numeric(x))
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep="\t", quote="")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
ds <- ds[ds$species!="?",]
key_of <- function(s) vapply(s, function(x){w<-strsplit(tolower(gsub("[()]","",x)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_")},"")
ds$k2 <- key_of(ds$species)
lu <- unique(ds[is.finite(n(ds$pi_snv)) & is.finite(n(ds$nc_value)), c("k2","pi_snv","nc_value","class")])
r  <- read.delim("results/vgp500/v1/variant_classes/species_rates_from_counts.tsv", sep="\t")
r$k2 <- key_of(r$species)
cn <- read.delim("results/vgp500/v1/swdef_audit/composition_nulls_swdef.tsv", sep="\t")
cn$k2 <- key_of(cn$species)
m <- merge(dv, lu, by.x="key", by.y="k2")
m <- merge(m, r[,c("k2","f_ch")], by.x="key", by.y="k2", all.x=TRUE)
m <- merge(m, cn[,c("k2","f_gc_changing_cpg_excl_approx")], by.x="key", by.y="k2", all.x=TRUE)
m$asym <- n(m$asym_noncpg); m$pi_surv <- n(m$pi_snv.y); m$nc <- n(m$nc_value); m$D <- n(m$pi_snv.x)
m$skew <- n(m$f_ch) - n(m$f_gc_changing_cpg_excl_approx)
m <- m[is.finite(m$asym) & is.finite(m$pi_surv) & is.finite(m$D) & m$D>0 & m$nc>0 & is.finite(m$skew),]
FISHC <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii")
f <- m[tolower(m$class) %in% FISHC,]
f$realistic <- (f$pi_surv/2) * pmax(f$skew,0) / (f$D * 0.8)
f <- f[order(-f$asym),]
cat("=== fish: observed asym vs REALISTIC contamination (measured poly skew x bound) ===\n")
cat(sprintf("%-28s %8s %10s %12s %10s\n","species","Nc","asym_obs","contam_real","share"))
for (i in seq_len(min(nrow(f),12))) { r <- f[i,]
  cat(sprintf("%-28s %8.1e %10.4f %12.4f %9.1f%%\n", substr(r$key,1,28), r$nc, r$asym,
      r$realistic, 100*r$realistic/max(abs(r$asym),1e-6))) }
cat("\npooled fish: median contam share of |asym| =",
    sprintf("%.1f%%", 100*median(f$realistic/pmax(abs(f$asym),1e-6))), "\n")
cat("sum realistic contam / sum |asym| =",
    sprintf("%.1f%%\n", 100*sum(f$realistic)/sum(abs(f$asym))))
# does the asym~Ne slope survive after subtracting realistic contamination?
f$asym_corr <- f$asym - f$realistic
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t")
ne$k2 <- key_of(ne$key)
f <- merge(f, ne[,c("k2","Ne_gc")], by.x="key", by.y="k2", all.x=TRUE)
f$lne <- log10(f$Ne_gc)
ff <- f[is.finite(f$lne),]
s1 <- summary(lm(asym ~ lne, ff))$coeff; s2 <- summary(lm(asym_corr ~ lne, ff))$coeff
cat(sprintf("\nfish asym ~ log10 Ne_gc: raw slope %+.4f (p=%.2g)\n", s1[2,1], s1[2,4]))
cat(sprintf("after contamination subtraction: slope %+.4f (p=%.2g), n=%d\n", s2[2,1], s2[2,4], nrow(ff)))
