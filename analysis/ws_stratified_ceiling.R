#!/usr/bin/env Rscript
# The W/S-stratified ceiling test: per-species pi at GC-changing vs
# GC-conserving sites (per aligned column, shared denominator), against
# census size. The gBGC-saturation prediction: the GC-changing stratum
# flattens at high Nc while the GC-conserving stratum keeps rising.
# Excludes screen-flagged species (protocol values); sensitivity on all
# species printed for comparison.
suppressPackageStartupMessages({ library(ape) })

v <- read.delim("/moosefs/erikg/vgp/pri_alt/results/variant_classes_swdef/all_swdef.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
sp <- read.delim("results/vgp500/v1/variant_classes/all.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
smap <- unique(sp[,c("asm_query","asm_target","species")])
v$k1 <- paste(v$query, v$target); v$k2 <- paste(v$target, v$query)
s1 <- smap; s1$k <- paste(s1$asm_query, s1$asm_target); s1$o <- s1$species
s2 <- smap; s2$k <- paste(s2$asm_target, s2$asm_query); s2$o <- s2$species
km <- rbind(s1[,c("k","o")], s2[,c("k","o")])
v$species <- km$o[match(v$k1, km$k)]
v <- v[!is.na(v$species),]
n <- function(x) suppressWarnings(as.numeric(v[[x]]))
v$pi_ch <- (n("n_AG")+n("n_CT")+n("n_AC")+n("n_GT"))/n("target_cols")
v$pi_co <- (n("n_AT")+n("n_CG"))/n("target_cols")

key_of <- function(s){w<-strsplit(tolower(gsub("[()]","",s)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_")}
agg <- aggregate(cbind(pi_ch, pi_co) ~ species, data=v, FUN=mean)
agg$key <- vapply(agg$species, key_of, "")

flag <- read.delim("results/vgp500/v1/swdef_audit/species_survey_protocol.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
fv <- suppressWarnings(as.numeric(flag$flag))
flagged_keys <- vapply(flag$species[!is.na(fv) & fv == 1], key_of, "")

nc <- read.delim("/moosefs/erikg/vgp/pri_alt/census/nc_master.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
ncv <- tapply(suppressWarnings(as.numeric(nc$nc_value)), vapply(nc$species, key_of, ""), function(x) x[1])

tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
map_tip <- function(k,tips){ if(k %in% tips) return(k); h<-tips[startsWith(tips,paste0(k,"_"))]; if(length(h)==1) h else NA_character_ }

pgls_slope <- function(d, yvar, label) {
  d <- d[!is.na(d$tip) & is.finite(d[[yvar]]) & d[[yvar]] > 0 & is.finite(d$nc) & d$nc > 0,]
  d <- d[!duplicated(d$tip),]
  if (nrow(d) < 20) { cat(sprintf("%-28s n=%d too few\n", label, nrow(d))); return(invisible()) }
  tr <- drop.tip(tree, setdiff(tree$tip.label, d$tip)); o <- match(tr$tip.label, d$tip)
  y <- pic(log10(d[[yvar]][o]), tr); x <- pic(log10(d$nc)[o], tr)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  # high-Nc segment slope (species with Nc > 1e7)
  hi <- d$nc > 1e7
  hi_slope <- NA; hi_p <- NA
  if (sum(hi) >= 10) {
    tr2 <- drop.tip(tree, setdiff(tree$tip.label, d$tip[hi])); o2 <- match(tr2$tip.label, d$tip)
    if (length(o2) == sum(hi) && length(unique(d$tip[hi])) == sum(hi)) {
      y2 <- pic(log10(d[[yvar]])[o2], tr2); x2 <- pic(log10(d$nc)[o2], tr2)
      f2 <- lm(y2 ~ x2 + 0); cf2 <- summary(f2)$coefficients
      hi_slope <- cf2[1,1]; hi_p <- cf2[1,4]
    }
  }
  cat(sprintf("%-28s n=%3d | PGLS slope %+.4f (p=%.3g) | high-Nc(>1e7) n=%2d slope %+.4f (p=%.3g) | median hi-Nc pi=%.5f\n",
      label, nrow(d), cf[1,1], cf[1,4], sum(hi), hi_slope, hi_p,
      if (sum(hi)>0) median(d[[yvar]][hi]) else NA))
}

for (set_label in c("screened (flagged excluded)", "all species")) {
  d <- agg
  if (set_label == "screened (flagged excluded)") d <- d[!(d$key %in% flagged_keys),]
  d$nc <- ncv[d$key]
  d <- d[!is.na(d$nc),]
  d$tip <- vapply(d$key, map_tip, "", tips=tree$tip.label)
  cat(sprintf("\n=== %s (n with Nc = %d) ===\n", set_label, nrow(d)))
  pgls_slope(d, "pi_co", "GC-conserving stratum")
  pgls_slope(d, "pi_ch", "GC-changing stratum")
  # stratum interaction (OLS on species values, log scale): does the slope differ?
  dd <- d[is.finite(d$pi_ch) & is.finite(d$pi_co),]
  dd$lnc <- log10(dd$nc)
  l_ch <- data.frame(pi=log10(dd$pi_ch), lnc=dd$lnc, stratum="changing")
  l_co <- data.frame(pi=log10(dd$pi_co), lnc=dd$lnc, stratum="conserving")
  ll <- rbind(l_ch, l_co)
  mi <- lm(pi ~ lnc * stratum, ll)
  ct <- summary(mi)$coefficients
  irow <- grep("lnc:stratum", rownames(ct))
  cat(sprintf("stratum x log10Nc interaction (OLS species-level): slope diff %+.4f (p=%.3g) [%s minus reference]
",
      ct[irow,1], ct[irow,4], sub("lnc:stratum", "", rownames(ct)[irow])))
  # the ratio test: pi_ch/pi_co vs Nc (ceiling predicts the ratio falls)
  dd$ratio <- dd$pi_ch/dd$pi_co
  dd <- dd[is.finite(dd$ratio),]
  d2 <- dd; d2$tip <- vapply(d2$key, map_tip, "", tips=tree$tip.label)
  d2 <- d2[!is.na(d2$tip),]; d2 <- d2[!duplicated(d2$tip),]
  tr <- drop.tip(tree, setdiff(tree$tip.label, d2$tip)); o <- match(tr$tip.label, d2$tip)
  y <- pic(log10(d2$ratio)[o], tr); x <- pic(log10(d2$nc)[o], tr)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  cat(sprintf("PGLS log10(pi_ch/pi_co) ~ log10Nc: slope %+.4f (p=%.3g), n=%d  [ceiling predicts negative]
",
      cf[1,1], cf[1,4], length(x)))
  cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
  clsv <- setNames(tolower(cls$class), vapply(cls$species, key_of, ""))
  FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii","holocephali","myxini","petromyzonti")
  d2$clade <- clsv[d2$key]
  for (g in c("mammalia","aves")) {
    s <- d2[tolower(d2$clade) == g,]
    s <- s[is.finite(s$ratio) & is.finite(s$nc) & !is.na(s$tip),]
    if (nrow(s) < 20) next
    tr3 <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o3 <- match(tr3$tip.label, s$tip)
    y3 <- pic(log10(s$ratio)[o3], tr3); x3 <- pic(log10(s$nc)[o3], tr3)
    f3 <- lm(y3 ~ x3 + 0); c3 <- summary(f3)$coefficients
    cat(sprintf("  %-9s n=%3d ratio slope %+.4f (p=%.3g)\n", g, length(x3), c3[1,1], c3[1,4]))
  }
  s <- d2[tolower(d2$clade) %in% FISH,]
  s <- s[is.finite(s$ratio) & is.finite(s$nc) & !is.na(s$tip),]
  if (nrow(s) >= 20) {
    tr3 <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o3 <- match(tr3$tip.label, s$tip)
    y3 <- pic(log10(s$ratio)[o3], tr3); x3 <- pic(log10(s$nc)[o3], tr3)
    f3 <- lm(y3 ~ x3 + 0); c3 <- summary(f3)$coefficients
    cat(sprintf("  %-9s n=%3d ratio slope %+.4f (p=%.3g)\n", "fish", length(x3), c3[1,1], c3[1,4]))
  # theory-native axis: pi_ch ~ log10(Ne_gc) per clade [ceiling predicts slope 0]
  ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
  d3 <- agg
  d3 <- d3[!(d3$key %in% flagged_keys),]
  d3$Ne <- ne$Ne_gc[match(d3$key, ne$key)]
  d3$clade <- clsv[d3$key]
  d3$clade[d3$clade %in% FISH] <- "fish"
  d3$tip <- vapply(d3$key, map_tip, "", tips=tree$tip.label)
  d3 <- d3[is.finite(d3$Ne) & d3$Ne > 0 & is.finite(d3$pi_ch) & d3$pi_ch > 0,]
  cat("PGLS log10(pi_ch) ~ log10(Ne_gc) per clade [ceiling predicts slope 0]:\n")
  for (g in c("fish","mammalia","aves")) {
    s3 <- d3[d3$clade == g & !is.na(d3$clade),]
    s3 <- s3[is.finite(s3$pi_ch) & is.finite(s3$Ne) & !is.na(s3$tip),]
    s3 <- s3[!duplicated(s3$tip),]
    if (nrow(s3) < 20) next
    tr4 <- drop.tip(tree, setdiff(tree$tip.label, s3$tip)); o4 <- match(tr4$tip.label, s3$tip)
    if (any(is.na(o4))) { cat(sprintf("  %s: tip match failed\n", g)); next }
    y4 <- pic(log10(s3$pi_ch)[o4], tr4); x4 <- pic(log10(s3$Ne)[o4], tr4)
    f4 <- lm(y4 ~ x4 + 0); c4 <- summary(f4)$coefficients
    cat(sprintf("  %-9s n=%3d slope %+.4f (p=%.3g) | Ne span %.1f orders\n", g, length(x4), c4[1,1], c4[1,4], log10(max(s3$Ne))-log10(min(s3$Ne))))
  }
  }
  hi <- dd[dd$nc > 1e7,]
  lo <- dd[dd$nc <= 1e7,]
  cat(sprintf("ratio medians: low-Nc n=%d %.3f | high-Nc n=%d %.3f
",
      nrow(lo), median(lo$ratio), nrow(hi), median(hi$ratio)))
}
