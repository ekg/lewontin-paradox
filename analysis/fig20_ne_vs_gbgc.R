#!/usr/bin/env Rscript
# fig20: unbiased Ne vs GC-biased conversion intensity.
#
# x = log10 Ne from GC-conserving heterozygosity (gBGC cannot touch these sites,
#     so this axis is not circular with the y-axis)
# y = substitution asymmetry, CpG-excluded (null = 0)
# The pooled fit is shown with a 95% CI; per-clade fits are drawn where n >= 40.
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t")
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep="\t")
cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv", sep="\t", stringsAsFactors=FALSE)
key_of <- function(s){w<-strsplit(tolower(gsub("[()]","",s)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_")}
d <- merge(data.frame(key=dv$key, asym=n(dv$asym_noncpg)), ne[,c("key","Ne_gc")], by="key")
d <- d[is.finite(d$asym) & is.finite(d$Ne_gc) & d$Ne_gc>0, ]
pool <- function(cl){cl<-tolower(cl); ifelse(cl %in% c("actinopterygii","teleostei","chondrostei","holostei","actinopteri"),"fish",
  ifelse(cl %in% c("reptilia","squamata","testudines"),"reptilia",cl))}
d$clade <- pool(cls$class[match(d$key, vapply(cls$species,key_of,""))])
d <- d[!is.na(d$clade), ]; d$lne <- log10(d$Ne_gc)
# group rare clades so the legend stays readable
tab <- table(d$clade)
d$clade[d$clade %in% names(tab)[tab < 15]] <- "other"
COLS <- c(fish="#2b83ba", mammalia="#d7191c", aves="#fdae61", amphibia="#008837", reptilia="#7b3294", other="#999999")
png("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width=1900, height=1350, res=175)
par(mar=c(4.6,4.8,3.4,1.4))
plot(d$lne, d$asym, pch=19, cex=0.75, col=adjustcolor(COLS[d$clade], 0.55), bty="l",
     xlab="log10 effective population size  (from GC-conserving heterozygosity)",
     ylab="GC-biased conversion intensity\n(GC-increasing minus GC-decreasing, CpG excluded)",
     main="Does conversion intensity rise with effective size?")
abline(h=0, lty=2, col="grey40", lwd=1.2)
m <- lm(asym ~ lne, d); cf <- summary(m)$coefficients
xs <- seq(min(d$lne), max(d$lne), length.out=100)
pr <- predict(m, newdata=data.frame(lne=xs), interval="confidence")
polygon(c(xs, rev(xs)), c(pr[,"lwr"], rev(pr[,"upr"])), col=adjustcolor("black",0.12), border=NA)
lines(xs, pr[,"fit"], lwd=2.6, col="black")
for (g in c("fish","mammalia","aves")) {
  s <- d[d$clade==g, ]; if (nrow(s) < 40) next
  mm <- lm(asym ~ lne, s); cx <- seq(min(s$lne), max(s$lne), length.out=60)
  lines(cx, predict(mm, newdata=data.frame(lne=cx)), lwd=2, col=COLS[g])
}
ns <- table(d$clade)
leg <- c(sprintf("pooled raw fit: %+.3f/decade (p=%.2f), n=%d", cf[2,1], cf[2,4], nrow(d)),
         "null: no conversion bias (asym = 0)",
         sprintf("%s (n=%d)", names(ns), as.integer(ns)))
legend("topleft", legend=leg, bty="n", cex=0.88,
       lty=c(1,2,rep(NA,length(ns))), lwd=c(2.6,1.2,rep(NA,length(ns))),
       pch=c(NA,NA,rep(19,length(ns))), col=c("black","grey40",COLS[names(ns)]))
dev.off()
cat(sprintf("pooled slope %+.4f (p=%.3g), n=%d\n", cf[2,1], cf[2,4], nrow(d)))
cat("wrote results/vgp500/v1/figs/fig20_ne_vs_gbgc.png\n")
