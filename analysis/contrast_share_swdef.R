#!/usr/bin/env Rscript
# Per-clade contrast-level diagnostics for asym ~ log10(Ne_gc) on the
# SweepGA-default (swdef) backbone. Mirrors the reconciliation and clade
# pooling of ne_clade_swdef.R exactly, so n matches per_clade_swdef.tsv.
# Reports per clade: PGLS slope/p, top-1 contrast share of squared signal,
# LOO slope range, Cook's D max.
suppressPackageStartupMessages({ library(ape) })

key_of <- function(s) { w <- strsplit(tolower(gsub("[()]","",s)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_") }
cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
clsv <- setNames(tolower(cls$class), vapply(cls$species, key_of, ""))
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t", quote="")
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep="\t", quote="")
d <- merge(data.frame(key=ne$key, Ne=suppressWarnings(as.numeric(ne$Ne_gc))),
           data.frame(key=dv$key, asym=suppressWarnings(as.numeric(dv$asym_noncpg))), by="key")
d <- d[!duplicated(d$key),]
d$class <- clsv[d$key]; d <- d[!is.na(d$class),]
FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri","holocephali","elasmobranchii","myxini","petromyzonti")
d$clade <- ifelse(d$class %in% FISH, "fish", d$class)
d$clade[d$class %in% c("reptilia","squamata","testudines")] <- "reptilia"
d <- d[d$clade %in% c("fish","mammalia","aves","amphibia","reptilia"),]
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
map_tip <- function(k,tips){ if(k %in% tips) return(k); h<-tips[startsWith(tips,paste0(k,"_"))]; if(length(h)==1) h else NA_character_ }
d$tip <- vapply(d$key, map_tip, "", tips=tree$tip.label)
d <- d[!is.na(d$tip) & is.finite(d$Ne) & d$Ne > 0 & is.finite(d$asym),]
d <- d[!duplicated(d$tip),]
d$x <- log10(d$Ne)

out <- data.frame()
for (cl in c("fish","mammalia","aves","amphibia","reptilia")) {
  s <- d[d$clade==cl,]
  if (nrow(s) < 15) next
  tr <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o <- match(tr$tip.label, s$tip)
  y <- pic(s$asym[o], tr); x <- pic(s$x[o], tr)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  contrib <- (x*cf[1,1])^2; tot <- sum(contrib)
  top1 <- 100*max(contrib)/tot
  loo <- vapply(seq_along(x), function(i) coef(lm(y[-i] ~ x[-i] + 0))[1], numeric(1))
  cd <- cooks.distance(f)
  out <- rbind(out, data.frame(clade=cl, n_contrasts=length(x),
    slope=signif(cf[1,1],4), p=signif(cf[1,4],3),
    top1_share_pct=round(top1,1), top5_share_pct=round(100*sum(sort(contrib,decreasing=TRUE)[1:5])/tot,1),
    loo_min=signif(min(loo),3), loo_max=signif(max(loo),3),
    loo_sign_flips=sum(sign(loo)!=sign(cf[1,1])),
    cooks_max=signif(max(cd),3), cooks_exceed=sum(cd > 4/length(x))))
  cat(sprintf("%-10s n=%3d slope=%+.4f p=%.3g | top1 %.1f%% top5 %.1f%% | LOO [%+.4f,%+.4f] flips %d | Cook'sD max %.3f (%d>4/n)\n",
      cl, length(x), cf[1,1], cf[1,4], top1, 100*sum(sort(contrib,decreasing=TRUE)[1:5])/tot,
      min(loo), max(loo), sum(sign(loo)!=sign(cf[1,1])), max(cd), sum(cd > 4/length(x))))
}
write.table(out, "results/vgp500/v1/analysis_ne/contrast_share_swdef.tsv", sep="\t", row.names=FALSE, quote=FALSE)
