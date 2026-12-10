#!/usr/bin/env Rscript
# The sign-structure table: per-clade PGLS at BOTH levels (polymorphism
# class-mix and substitution asymmetry) on BOTH axes (census Nc and
# coalescent Ne_gc), swdef backbone, official VGP tree.
#
# Levels:
#   poly  : response = log10(pi_gc_changing / pi_gc_conserving) from the
#           authoritative per-species rates recomputed from counts
#           (variant_classes/species_rates_from_counts.tsv).
#   asym  : response = substitution asymmetry, CpG-excluded
#           (divergence_v2.tsv asym_noncpg).
# Axes:
#   Nc    : log10 actual census size (the exogenous axis; compressor
#           predicts flat asym here).
#   Ne_gc : log10 derived coalescent Ne (theory-native for asym:
#           gamma = 4 Ne u delta).
#   Rgc   : log10(pi_co / d_co) mu-free proxy (divergence-anchored Ne;
#           divides out mutation-rate variation at the cost of carrying
#           t_div) — sensitivity for the fish clade where mu varies most.
# Screen: flagged species excluded from poly (screen protocol); asym rows
# have no screen flag issue (divergence is cross-species) but flagged
# species are marked and a screened version is also reported.
#
# Output: results/vgp500/v1/swdef_audit/sign_structure.tsv
# Usage: Rscript analysis/sign_structure.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]
ds$k2 <- key_of(ds$species)
lu <- unique(ds[is.finite(n(ds$nc_value)), c("k2", "nc_value", "class")])
fl <- read.delim("results/vgp500/v1/swdef_audit/species_survey_protocol.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
fl$k2 <- key_of(fl$species)
flagmap <- setNames(fl$flag, fl$k2)

FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri",
          "elasmobranchii","holocephali","myxini","petromyzonti")
cl_of <- function(cc) { cc <- tolower(cc)
  if (cc %in% FISH) "fish" else if (cc %in% c("reptilia","squamata","testudines")) "reptilia" else cc }

# --- polymorphism level ---
r <- read.delim("results/vgp500/v1/variant_classes/species_rates_from_counts.tsv", sep = "\t")
r$k2 <- key_of(r$species)
r <- merge(r, lu, by = "k2")
r$flag <- flagmap[r$k2]
r <- r[is.finite(r$pi_ch) & r$pi_ch > 0 & r$pi_co > 0 & is.finite(n(r$nc_value)), ]
r$nc <- n(r$nc_value)
r$y <- log10(r$pi_ch / r$pi_co); r$x <- log10(r$nc)
r$clade <- vapply(r$class, cl_of, "")
r$tip <- r$k2

# --- substitution level ---
dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
a <- merge(dv, ne[, c("key", "Ne_gc")], by.x = "key", by.y = "key", all.x = TRUE)
a <- merge(a, lu, by.x = "key", by.y = "k2", all.x = TRUE)
# survey pi lookup for the Rgc proxy (lu carries no pi column)
pisv <- unique(ds[is.finite(n(ds$pi_snv)), c("k2", "pi_snv")])
names(pisv)[2] <- "pi_surv"
a <- merge(a, pisv, by.x = "key", by.y = "k2", all.x = TRUE)
a$flag <- flagmap[a$key]
a$asym <- n(a$asym_noncpg); a$Ne <- n(a$Ne_gc); a$nc <- n(a$nc_value)
# mu-free proxy: d_co = GC-conserving divergence density
a$d_co <- (n(a$mismatches) - n(a$gc_up) - n(a$gc_down)) / n(a$target_cols)
a$Rgc <- ifelse(is.finite(a$pi_surv) & a$d_co > 0,
                log10(a$pi_surv / a$d_co), NA)   # pi_co_survey/d_co
a <- a[is.finite(a$asym) & !duplicated(a$key), ]
a$clade <- vapply(a$class, cl_of, "")
a$tip <- a$key

map_tip <- function(k, tips) { if (k %in% tips) k else {
  h <- tips[startsWith(tips, paste0(k, "_"))]; if (length(h) == 1) h else NA_character_ } }
for (df in list("r", "a")) {
  d0 <- get(df)
  d0$tip <- vapply(d0$tip, map_tip, "", tips = tree$tip.label)
  assign(df, d0[!is.na(d0$tip) & !duplicated(d0$tip), ])
}

pgls <- function(d, yv, xv, cl, screened) {
  s <- d[d$clade == cl, ]
  if (screened) s <- s[is.na(s$flag) | s$flag != 1, ]
  s <- s[is.finite(s[[yv]]) & is.finite(s[[xv]]), ]
  if (nrow(s) < 15) return(NULL)
  tr <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o <- match(tr$tip.label, s$tip)
  y <- pic(s[[yv]][o], tr); x <- pic(s[[xv]][o], tr)
  if (sd(x) == 0) return(NULL)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  data.frame(level = ifelse(yv == "asym", "asym", "poly"),
             axis = ifelse(xv == "x", "x_nc", xv), clade = cl, screened = screened,
             n_contrasts = length(x), slope = signif(cf[1, 1], 4),
             p = signif(cf[1, 4], 3))
}

# axis columns: build x_nc/x_ne in `a` BEFORE the fits
a$x_nc <- log10(a$nc); a$x_ne <- log10(a$Ne)

out <- do.call(rbind, c(
  lapply(c("fish","mammalia","aves","amphibia","reptilia"), function(cl)
    pgls(r, "y", "x", cl, screened = TRUE)),
  lapply(c("fish","mammalia","aves","amphibia","reptilia"), function(cl)
    pgls(a, "asym", "x_nc", cl, screened = FALSE)),
  lapply(c("fish","mammalia","aves","amphibia","reptilia"), function(cl)
    pgls(a, "asym", "x_ne", cl, screened = FALSE)),
  lapply(c("fish","mammalia","aves"), function(cl)
    pgls(a, "asym", "Rgc", cl, screened = FALSE))))

cat("=== sign-structure table (PGLS, official VGP tree) ===\n")
print(out, row.names = FALSE)
write.table(out, "results/vgp500/v1/swdef_audit/sign_structure.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n=== Mantella screen status (ask 4) ===\n")
mk <- "mantella_aurantiaca"
cat("flag:", flagmap[[mk]], "(1 = flagged, NA/0 = passes)\n")
mr <- r[r$k2 == mk, ]
if (nrow(mr)) cat(sprintf("n_pairs=%d pi_ch=%.5f pi_co=%.5f ratio=%.2f\n",
                          mr$n_pairs, mr$pi_ch, mr$pi_co, mr$pi_ch / mr$pi_co))
cat("\nwrote results/vgp500/v1/swdef_audit/sign_structure.tsv\n")
