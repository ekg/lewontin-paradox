#!/usr/bin/env Rscript
# Two-compartment partition: core / fast-fringe / saturated-junk per species,
# from the 1 Mb windowed class census (100 kb as scale check).
# Nothing is excluded: all three compartments are measured and reported.
suppressPackageStartupMessages({ library(ape) })

ROWS1 <- "/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1"
ROWS01 <- "/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win01"

sp <- read.delim("results/vgp500/v1/variant_classes/all.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
smap <- unique(sp[,c("asm_query","asm_target","species")])
files <- list.files(ROWS1, pattern="\\.win$")
cat(sprintf("1 Mb window files: %d\n", length(files)))

acc <- list()
for (f in files) {
  pair <- sub("\\.win$","",f)
  a <- sub("_vs_.*","",pair); b <- sub(".*_vs_","",pair)
  m <- smap[(smap$asm_query==a & smap$asm_target==b) | (smap$asm_query==b & smap$asm_target==a),]
  if (nrow(m)==0) next
  w <- try(read.delim(file.path(ROWS1,f), sep="\t", header=FALSE, stringsAsFactors=FALSE), silent=TRUE)
  if (inherits(w,"try-error") || nrow(w)==0) next
  names(w) <- c("seq","start","end","aligned","AT","CG","AG","CT","AC","GT","cpg","cpgAT","cpgCG")
  w$mm <- w$AT+w$CG+w$AG+w$CT+w$AC+w$GT
  w$dens <- w$mm/pmax(1,w$aligned)
  w$ts <- (w$AG+w$CT)/pmax(1,w$mm)
  acc[[length(acc)+1]] <- data.frame(species=m$species[1], pair=pair, w[,c("aligned","mm","dens","ts","AT","CG","AG","CT","AC","GT")])
}
W <- do.call(rbind, acc)
cat(sprintf("windows: %d | species: %d\n", nrow(W), length(unique(W$species))))

compartmentalize <- function(w) {
  # species-relative baselines
  d0 <- median(w$dens[w$aligned>10000], na.rm=TRUE)
  if (!is.finite(d0) || d0==0) return(NULL)
  ts0 <- suppressWarnings(median(w$ts[w$dens <= 2*d0 & w$mm>0], na.rm=TRUE))
  if (!is.finite(ts0)) ts0 <- 0.5
  hi <- w$dens > 2*d0
  comp <- ifelse(!hi, "core", ifelse(w$ts >= ts0 - 0.05, "fringe", "junk"))
  comp[is.na(comp)] <- "core"
  data.frame(
    n_win=nrow(w),
    aligned=sum(w$aligned), mm=sum(w$mm),
    f_core  = sum(w$aligned[comp=="core"])/sum(w$aligned),
    f_fringe= sum(w$aligned[comp=="fringe"])/sum(w$aligned),
    f_junk  = sum(w$aligned[comp=="junk"])/sum(w$aligned),
    pi_core  = sum(w$mm[comp=="core"])/pmax(1,sum(w$aligned[comp=="core"])),
    pi_fringe= sum(w$mm[comp=="fringe"])/pmax(1,sum(w$aligned[comp=="fringe"])),
    pi_junk  = sum(w$mm[comp=="junk"])/pmax(1,sum(w$aligned[comp=="junk"])),
    ts_core  = sum(w$AG[comp=="core"]+w$CT[comp=="core"])/pmax(1,sum(w$mm[comp=="core"])),
    ts_fringe= sum(w$AG[comp=="fringe"]+w$CT[comp=="fringe"])/pmax(1,sum(w$mm[comp=="fringe"])),
    ts_junk  = sum(w$AG[comp=="junk"]+w$CT[comp=="junk"])/pmax(1,sum(w$mm[comp=="junk"])),
    ratio_core  = sum(w$AG[comp=="core"]+w$CT[comp=="core"]+w$AC[comp=="core"]+w$GT[comp=="core"])/pmax(1,sum(w$AT[comp=="core"]+w$CG[comp=="core"])),
    ratio_fringe= sum(w$AG[comp=="fringe"]+w$CT[comp=="fringe"]+w$AC[comp=="fringe"]+w$GT[comp=="fringe"])/pmax(1,sum(w$AT[comp=="fringe"]+w$CG[comp=="fringe"]))
  )
}

per_dir <- do.call(rbind, lapply(split(W, paste(W$species, W$pair)), compartmentalize))
per_dir$species <- sub("^(.*?) GCA.*", "\\1", rownames(per_dir)) # placeholder fix below
# proper species from the split key
keys <- strsplit(rownames(per_dir), " (?=GCA|GCF)", perl=TRUE)
per_dir$species <- sapply(keys, `[`, 1)
per_dir$pair <- sapply(keys, function(k) if (length(k)>1) k[2] else "")
S <- aggregate(cbind(n_win, aligned, mm, f_core, f_fringe, f_junk, pi_core, pi_fringe, pi_junk, ts_core, ts_fringe, ts_junk, ratio_core, ratio_fringe) ~ species, data=per_dir, FUN=mean)
cat(sprintf("species compartmentalized: %d\n", nrow(S)))
write.table(S, "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv", sep="\t", row.names=FALSE, quote=FALSE)

# ---- joins and tests ----
key_of <- function(s){w<-strsplit(tolower(gsub("[()]","",s)),"[ _]+")[[1]]; paste(w[1],w[2],sep="_")}
S$key <- vapply(S$species, key_of, "")
nc <- read.delim("/moosefs/erikg/vgp/pri_alt/census/nc_master.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
ncv <- tapply(suppressWarnings(as.numeric(nc$nc_value)), vapply(nc$species, key_of, ""), function(x) x[1])
S$nc <- ncv[S$key]
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
S$Ne <- ne$Ne_gc[match(S$key, ne$key)]
cls <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
clsv <- setNames(tolower(cls$class), vapply(cls$species, key_of, ""))
S$clade <- clsv[S$key]
FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri","elasmobranchii","holocephali","myxini","petromyzonti")
S$clade[S$clade %in% FISH] <- "fish"
S$clade[S$clade %in% c("reptilia","squamata","testudines")] <- "reptilia"
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
map_tip <- function(k,tips){ if(k %in% tips) return(k); h<-tips[startsWith(tips,paste0(k,"_"))]; if(length(h)==1) h else NA_character_ }
S$tip <- vapply(S$key, map_tip, "", tips=tree$tip.label)
S <- S[!is.na(S$tip) & !duplicated(S$tip),]

pgls <- function(d, y, x, g="all") {
  ss <- if (g=="all") d else d[d$clade==g,]
  ss <- ss[is.finite(ss[[y]]) & ss[[y]]>0 & is.finite(ss[[x]]),]
  if (nrow(ss) < 15) return("n<15")
  tr <- drop.tip(tree, setdiff(tree$tip.label, ss$tip)); o <- match(tr$tip.label, ss$tip)
  f <- lm(pic(ss[[y]][o], tr) ~ pic(log10(ss[[x]])[o], tr) + 0); cf <- summary(f)$coefficients
  sprintf("n=%3d slope %+.4f (p=%.3g)", length(o), cf[1,1], cf[1,4])
}

cat("\n=== two-speed prediction: fringe fraction falls with Ne? ===\n")
cat("f_fringe ~ log10 Nc :", pgls(S, "f_fringe", "nc"), "\n")
cat("f_fringe ~ log10 Ne_gc :", pgls(S, "f_fringe", "Ne"), "\n")
for (g in c("fish","mammalia","aves")) cat(sprintf("  %-9s f_fringe ~ log10 Nc: %s\n", g, pgls(S, "f_fringe", "nc", g)))

cat("\n=== compression by compartment: pi_core and pi_fringe vs log10 Nc ===\n")
for (g in c("all","fish","mammalia","aves")) {
  cat(sprintf("  %-8s pi_core ~ log10Nc: %s | pi_fringe ~ log10Nc: %s\n", g,
      pgls(S, "pi_core", "nc", g), pgls(S, "pi_fringe", "nc", g)))
}

cat("\n=== junk fraction vs Nc (filter-bias channel) ===\n")
cat("f_junk ~ log10 Nc :", pgls(S, "f_junk", "nc"), "\n")
for (g in c("fish","mammalia","aves")) cat(sprintf("  %-9s: %s\n", g, pgls(S, "f_junk", "nc", g)))

cat("\n=== class ratio by compartment vs Ne (gBGC 3-way: does the fringe differ?) ===\n")
for (g in c("all","fish","mammalia","aves")) {
  cat(sprintf("  %-8s ratio_core ~ log10Ne: %s | ratio_fringe ~ log10Ne: %s\n", g,
      pgls(S, "ratio_core", "Ne", g), pgls(S, "ratio_fringe", "Ne", g)))
}

cat("\n=== the 106 flagged species: where do they land? ===\n")
flag <- read.delim("results/vgp500/v1/swdef_audit/species_survey_protocol.tsv", sep="\t", quote="", stringsAsFactors=FALSE)
fv <- suppressWarnings(as.numeric(flag$flag))
fk <- vapply(flag$species[!is.na(fv) & fv==1], key_of, "")
S$was_flagged <- S$key %in% fk
cat(sprintf("flagged species in compartment set: %d | median f_junk: flagged %.3f vs unflagged %.3f | median f_fringe: flagged %.3f vs unflagged %.3f\n",
  sum(S$was_flagged), median(S$f_junk[S$was_flagged]), median(S$f_junk[!S$was_flagged]),
  median(S$f_fringe[S$was_flagged]), median(S$f_fringe[!S$was_flagged])))
print(summary(S$f_junk[S$was_flagged]))
