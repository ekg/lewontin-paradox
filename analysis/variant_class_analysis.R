#!/usr/bin/env Rscript
# Site-class-resolved heterozygosity vs census size.
#
# Reads the vc_count output (one row per pair per alignment direction), averages
# the directions, joins actual census sizes, and asks whether the fraction of
# heterozygotes that are GC-changing falls as population size grows -- the
# prediction of gBGC and not of linked selection.
#
# gBGC acts only on heterozygotes whose alleles differ in GC class; AT and CG
# substitutions conserve the class and are structurally immune. Linked selection
# is blind to GC class, so it compresses both equally and leaves the fraction
# unchanged. The discriminating statistics are therefore
#   f_gc_changing = (AG+CT+AC+GT) / (all classified substitutions)
# and the slope of log pi_gc_changing - log pi_gc_conserving against log Nc.
#
# Usage: variant_class_analysis.R [variant_classes.tsv] [outdir]
suppressPackageStartupMessages({ library(ape) })

args <- commandArgs(trailingOnly = TRUE)
cls_file <- if (length(args) >= 1) args[1] else
  "results/vgp500/v1/variant_classes/all.tsv"
outdir <- if (length(args) >= 2) args[2] else "results/vgp500/v1/variant_classes"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

TREE <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
NC   <- "/moosefs/erikg/vgp/pri_alt/census/nc_master.tsv"

v <- read.delim(cls_file, sep = "\t", stringsAsFactors = FALSE)
v <- v[v$validated == "yes", ]
cat(sprintf("rows: %d  pairs: %d  species: %d\n",
            nrow(v), length(unique(v$pair_id)), length(unique(v$species))))

# A non-zero `unclassified` means a mismatch whose bases could not be assigned a
# class -- an ambiguity code (N/R/Y/...) in the assembly rather than a coordinate
# error. Observed values are a single base out of ~20 million, so these are kept;
# anything above 1e-4 of mismatches would signal a real problem and is dropped.
v$frac_unclassified <- v$unclassified / pmax(1, v$mismatches)
if (any(v$frac_unclassified > 1e-4)) {
  cat(sprintf("WARNING: %d rows have >0.01%% unclassified mismatches; dropping\n",
              sum(v$frac_unclassified > 1e-4)))
  v <- v[v$frac_unclassified <= 1e-4, ]
} else if (any(v$unclassified > 0)) {
  cat(sprintf("note: %d rows carry a stray ambiguity base (max %g of ~%g mismatches)\n",
              sum(v$unclassified > 0), max(v$unclassified), max(v$mismatches)))
}

num <- function(x) suppressWarnings(as.numeric(x))
agg <- function(x) mean(x, na.rm = TRUE)
d <- aggregate(cbind(pi_snv, f_gc_changing, pi_gc_changing, pi_gc_conserving,
                     cpg = I(cpg_mismatches / mismatches),
                     mism = mismatches, cols = target_cols) ~ species,
               data = transform(v, pi_snv = num(pi_snv),
                                f_gc_changing = num(f_gc_changing),
                                pi_gc_changing = num(pi_gc_changing),
                                pi_gc_conserving = num(pi_gc_conserving),
                                cpg_mismatches = num(cpg_mismatches),
                                mismatches = num(mismatches),
                                target_cols = num(target_cols)),
               FUN = agg)
cat(sprintf("species after aggregation: %d\n", nrow(d)))

# join census size
nc <- read.delim(NC, sep = "\t", stringsAsFactors = FALSE, quote = "")
# nc_master stores binomials lowercased with an underscore; match on first two words
key_of <- function(s) {
  w <- strsplit(tolower(gsub("[()]", "", s)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_")
}
ncv <- tapply(suppressWarnings(as.numeric(nc$nc_value)),
              vapply(nc$species, key_of, ""), function(x) x[1])
d$key <- vapply(d$species, key_of, "")
d$nc <- ncv[d$key]
cat(sprintf("species with actual Nc: %d\n", sum(!is.na(d$nc))))

# ---- the two discriminating statistics -------------------------------------
sp <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 4) return(c(rho = NA, p = NA, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}
report <- function(label, x, y) {
  s <- sp(x, y)
  cat(sprintf("  %-42s rho=%+.3f  p=%.4g  n=%d\n", label, s["rho"], s["p"], s["n"]))
  s
}

cat("\n-- fraction of substitutions that are GC-changing vs diversity --\n")
report("f_gc_changing  ~ pi_snv",    d$pi_snv, d$f_gc_changing)
if (sum(!is.na(d$nc)) >= 5)
  report("f_gc_changing  ~ log10 Nc", log10(d$nc), d$f_gc_changing)

cat("\n-- the class contrast (gBGC-specific) --\n")
lr <- log10(d$pi_gc_changing) - log10(d$pi_gc_conserving)
d$log_ratio <- lr
report("log(pi_gc_chg / pi_gc_con)", d$pi_snv, lr)
if (sum(!is.na(d$nc)) >= 5)
  report("log(pi_gc_chg / pi_gc_con) ~ log10 Nc", log10(d$nc), lr)

cat("\n-- control: CpG share should not trend, else it confounds --\n")
report("CpG share of mismatches ~ pi_snv", d$pi_snv, d$cpg)

# ---- regressions -----------------------------------------------------------
fit_report <- function(form, dat, label) {
  vars <- all.vars(form)
  dat <- dat[complete.cases(dat[, vars, drop = FALSE]), ]
  if (nrow(dat) < 6) { cat(sprintf("  %-42s (too few rows)\n", label)); return(invisible(NULL)) }
  m <- lm(form, data = dat)
  cf <- summary(m)$coefficients
  if (nrow(cf) < 2) return(invisible(NULL))
  cat(sprintf("  %-42s slope=%+.4f  p=%.3g  R2=%.3f  n=%d\n",
              label, cf[2, 1], cf[2, 4], summary(m)$r.squared, nrow(dat)))
  invisible(m)
}
cat("\n-- regressions on log10 scale --\n")
dd <- d[!is.na(d$nc), ]
fit_report(f_gc_changing ~ log10(pi_snv), d,  "f_gc_changing ~ log10 pi")
if (nrow(dd) >= 6) fit_report(f_gc_changing ~ log10(nc), dd, "f_gc_changing ~ log10 Nc")
fit_report(log_ratio ~ log10(pi_snv), d,     "log ratio ~ log10 pi")
if (nrow(dd) >= 6) fit_report(log_ratio ~ log10(nc), dd, "log ratio ~ log10 Nc")

# ---- phylogenetic independent contrasts ------------------------------------
if (file.exists(TREE) && nrow(dd) >= 10) {
  tre <- read.tree(TREE)
  dd$tip <- vapply(dd$species, key_of, "")
  dd <- dd[dd$tip %in% tre$tip.label, ]
  dd <- dd[!duplicated(dd$tip), ]
  if (nrow(dd) >= 10) {
    tr <- drop.tip(tre, setdiff(tre$tip.label, dd$tip))
    cat(sprintf("\n-- PGLS-IC on the official VGP tree (n=%d) --\n", nrow(dd)))
    pgls <- function(yvar, xvar, label) {
      s <- dd
      if (any(!is.finite(s[[yvar]])) || any(!is.finite(s[[xvar]]))) return(invisible(NULL))
      or <- match(tr$tip.label, s$tip)
      y <- pic(s[[yvar]][or], tr); x <- pic(s[[xvar]][or], tr)
      m <- lm(y ~ x + 0)
      cf <- summary(m)$coefficients
      cat(sprintf("  %-42s slope=%+.4f  p=%.3g  n=%d\n", label, cf[1, 1], cf[1, 4], nrow(s)))
    }
    pgls("f_gc_changing", "log10_nc", "f_gc_changing ~ log10 Nc") # placeholder
    dd$log10_nc <- log10(dd$nc)
    dd$log10_pi <- log10(dd$pi_snv)
    pgls("f_gc_changing", "log10_nc", "f_gc_changing ~ log10 Nc")
    pgls("f_gc_changing", "log10_pi", "f_gc_changing ~ log10 pi")
    pgls("log_ratio",     "log10_nc", "log ratio ~ log10 Nc")
    pgls("log_ratio",     "log10_pi", "log ratio ~ log10 pi")
  }
}

write.table(d, file.path(outdir, "variant_class_analysis.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("\nwrote %s\n", file.path(outdir, "variant_class_analysis.tsv")))
