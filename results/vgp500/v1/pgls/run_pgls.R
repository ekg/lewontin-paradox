#!/usr/bin/env Rscript
# PGLS via independent contrasts, within-class dated trees (v2 - robust matching).
suppressWarnings(suppressMessages(library(ape)))

normalize <- function(x) {
  x <- tolower(trimws(gsub("_", " ", x)))
  parts <- strsplit(x, " ")[[1]]
  if (length(parts) >= 2) paste(parts[1:2], collapse = " ") else x
}

clean_mamphy <- function(tips) {
  sapply(tips, function(t) {
    t <- sub("^_?", "", t)
    parts <- strsplit(gsub("_", " ", t), " ")[[1]]
    if (length(parts) >= 2) paste(parts[1:2], collapse = " ") else t
  })
}

contrasts_reg <- function(tree, dat, xvar, yvar, label, out) {
  tips_n <- sapply(tree$tip.label, normalize)          # normalized tip labels (parallel to tree$tip.label)
  names(tips_n) <- NULL
  dat2 <- dat[!is.na(dat[[xvar]]) & !is.na(dat[[yvar]]) &
              suppressWarnings(as.numeric(dat[[xvar]])) > 0 &
              suppressWarnings(as.numeric(dat[[yvar]])) > 0, ]
  dat2 <- dat2[!duplicated(dat2$binom), ]
  m <- match(dat2$binom, tips_n)
  ok <- which(!is.na(m))
  if (length(ok) < 10) { cat(sprintf("%-28s n<10 - skipped\n", label)); return(invisible()) }
  keep_idx <- m[ok]                                    # positions in tree$tip.label
  # collapse normalized-label collisions inside the tree (synonym/subspecies rows)
  keep_lab <- tips_n[keep_idx]
  keep_idx <- keep_idx[!duplicated(keep_lab)]
  tr <- drop.tip(tree, tree$tip.label[-keep_idx])
  tr$tip.label <- sapply(tr$tip.label, normalize)
  tr$tip.label <- make.unique(tr$tip.label)             # never let labels collide
  # drop remaining singleton nodes
  while (any(tabulate(tr$edge[,1]) == 1)) tr <- collapse.singles(tr)
  x <- log10(suppressWarnings(as.numeric(dat2[ok, xvar]))); names(x) <- tips_n[m[ok]]
  y <- log10(suppressWarnings(as.numeric(dat2[ok, yvar]))); names(y) <- tips_n[m[ok]]
  common <- intersect(names(x), tr$tip.label)
  if (length(common) < 10) { cat(sprintf("%-28s overlap<10 - skipped\n", label)); return(invisible()) }
  x <- x[common]; y <- y[common]
  tr2 <- drop.tip(tr, setdiff(tr$tip.label, common))
  cx <- pic(x, tr2); cy <- pic(y, tr2)
  fit <- lm(cy ~ cx - 1)
  ols <- lm(y ~ x)
  cat(sprintf("%-28s n=%3d  PGLS-IC slope=%+.4f (p=%.3g)   raw OLS slope=%+.4f (p=%.3g)\n",
      label, length(common), coef(fit)[1], summary(fit)$coefficients[1,4],
      coef(ols)[2], summary(ols)$coefficients[2,4]))
  writeLines(sprintf("%s\t%s\t%d\t%.4f\t%.3g\t%.4f\t%.3g", label, xvar, length(common),
      coef(fit)[1], summary(fit)$coefficients[1,4], coef(ols)[2], summary(ols)$coefficients[2,4]), out)
}

main <- function() {
  d <- read.delim("/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv",
                  sep = "\t", quote = "", colClasses = "character")
  d$pi <- suppressWarnings(as.numeric(d$pi_snv))
  d$mass <- suppressWarnings(as.numeric(d$body_mass_g))
  d$nc <- suppressWarnings(as.numeric(d$nc_value))
  # body_mass fallback to myhrvold handled by caller: use best available
  d$mass <- ifelse(is.na(d$mass), suppressWarnings(as.numeric(d$myhrvold_body_mass_g)), d$mass)
  d$binom <- sapply(d$species, normalize)
  dat <- d[, c("binom", "pi", "mass", "nc")]
  out <- file("/moosefs/erikg/vgp/trees/pgls_results.tsv", "w")
  writeLines("label\txvar\tn\tpgls_slope\tpgls_p\tols_slope\tols_p", out)

  mam <- read.nexus("/moosefs/erikg/vgp/trees/mamphy_mcc.tre")
  mam$tip.label <- clean_mamphy(mam$tip.label)
  contrasts_reg(mam, dat, "mass", "pi", "mammals: mass", out)
  contrasts_reg(mam, dat, "nc", "pi", "mammals: Nc", out)

  bird <- read.tree("/moosefs/erikg/vgp/trees/bird_tree_clootl.tre")
  contrasts_reg(bird, dat, "mass", "pi", "birds: mass", out)
  contrasts_reg(bird, dat, "nc", "pi", "birds: Nc", out)

  fish <- read.tree("/moosefs/erikg/vgp/trees/actinopt_treePL.tre")
  contrasts_reg(fish, dat, "mass", "pi", "fish: mass", out)
  contrasts_reg(fish, dat, "nc", "pi", "fish: Nc", out)

  close(out)
  cat("written pgls_results.tsv\n")
}
main()
