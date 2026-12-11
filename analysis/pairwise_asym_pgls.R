#!/usr/bin/env Rscript
# (A) Reviewer addendum: the divergence asymmetry is PAIRWISE-RELATIVE, not
# terminal-branch — run_divergence.sh uses one extant relative per focal
# species, and 123 of the pairs are reciprocal (246/472 rows). The asymmetry
# of a pair depends on BOTH species' Ne (reviewer's multiple regression:
# query +0.040 p=5.5e-4, outgroup -0.048 p=7e-5). This script runs the
# phylogenetic version with the pair structure handled explicitly:
#
#   (i)   PGLS, ONE ROW PER PAIR (orientation-averaged for reciprocal
#         pairs), response = signed pairwise asymmetry from the query's
#         perspective, covariate = log10 Ne(query) - log10 Ne(outgroup);
#         per clade + pooled.
#   (ii)  two-row version with PAIR-CLUSTERED standard errors (sandwich),
#         as the non-phylogenetic sensitivity.
#   (iii) orientation-bias check: is the query/outgroup assignment
#         systematically related to Ne (nearest-relative choice)?
#
# Sources: divergence_v2.tsv, ne_gccons_swdef.tsv, dataset (class),
#          official VGP tree.
# Output: results/vgp500/v1/swdef_audit/pairwise_asym_pgls.tsv
# Usage: Rscript analysis/pairwise_asym_pgls.R
suppressPackageStartupMessages({ library(ape) })
n <- function(x) suppressWarnings(as.numeric(x))
key_of <- function(s) vapply(s, function(x) {
  w <- strsplit(tolower(gsub("[()]", "", x)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_") }, "")

dv <- read.delim("results/vgp500/v1/divergence_v2.tsv", sep = "\t", quote = "")
ne <- read.delim("results/vgp500/v1/ne_gccons_swdef.tsv", sep = "\t")
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                 sep = "\t", quote = "", stringsAsFactors = FALSE)
ds <- ds[ds$species != "?", ]
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")

dv$asym <- n(dv$asym_noncpg)
dv$Ne_q <- ne$Ne_gc[match(dv$key, ne$key)]
dv$Ne_o <- ne$Ne_gc[match(dv$out_key, ne$key)]
dv$class <- ds$class[match(dv$key, key_of(ds$species))]
dv <- dv[is.finite(dv$asym) & is.finite(dv$Ne_q) & is.finite(dv$Ne_o) &
         dv$Ne_q > 0 & dv$Ne_o > 0 & !is.na(dv$class), ]
dv$lq <- log10(dv$Ne_q); dv$lo <- log10(dv$Ne_o)
dv$dNe <- dv$lq - dv$lo

# pair id (unordered); reciprocal detection
dv$pid <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"),
                 dv$key, dv$out_key)
recip <- names(table(dv$pid))[table(dv$pid) == 2]
dv$recip <- dv$pid %in% recip
cat(sprintf("rows=%d  pairs=%d  reciprocal pairs=%d (%d rows)\n",
            nrow(dv), length(unique(dv$pid)), length(recip), sum(dv$recip)))

# (iii) orientation bias: does query selection track Ne?
mean_dNe_recip <- mean(dv$dNe[dv$recip])
cat(sprintf("(iii) orientation check: mean dNe over reciprocal rows = %+.3f (0 = symmetric choice)\n",
            mean_dNe_recip))
orr <- ifelse(dv$recip, "recip", "single")
for (g in unique(orr)) {
  s <- dv[orr == g, ]
  cat(sprintf("   %s: mean dNe = %+.3f, median %+.3f\n", g,
              mean(s$dNe), median(s$dNe)))
}

# (i) one row per pair, CANONICAL ORIENTATION (reviewer catch: the earlier
# orientation-AVERAGED construction zeroed every reciprocal pair's dNe
# AND asym — the two orientations anti-correlate (-0.48), so mean(+d,-d)=0
# — making the 123 reciprocal pairs uninformative zero-x rows). Fix: one
# canonical row per pair, the lexicographically-smaller query key; flipping
# both signs leaves y = beta*x unchanged, so the choice is arbitrary but
# consistent across pairs.
canon <- dv[order(dv$pid, dv$key), ]
canon <- canon[!duplicated(canon$pid), ]   # first row per pid = lexicographically-smaller query
pr <- canon
pr$asym_pair <- pr$asym; pr$dNe_pair <- pr$dNe
cat(sprintf("one-row canonical: n_pairs=%d (reciprocal pairs now contribute magnitude)\n",
            nrow(pr)))
pr$tip <- vapply(pr$key, function(k) if (k %in% tree$tip.label) k else {
  h <- tree$tip.label[startsWith(tree$tip.label, paste0(k, "_"))]
  if (length(h) == 1) h else NA_character_ }, "")
pr <- pr[!is.na(pr$tip) & !duplicated(pr$tip), ]

FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri",
          "elasmobranchii","holocephali","myxini","petromyzonti")
cl_of <- function(cc) { cc <- tolower(cc)
  if (cc %in% FISH) "fish" else if (cc %in% c("reptilia","squamata","testudines")) "reptilia" else cc }
pr$clade <- vapply(pr$class, cl_of, "")

out <- data.frame()
cat("\n(i) PGLS, one row per pair, asym_pair ~ dNe_pair (log10 Ne difference):\n")
for (cl in c("pooled", "fish", "mammalia", "aves")) {
  s <- if (cl == "pooled") pr else pr[pr$clade == cl, ]
  if (nrow(s) < 25) next
  tr <- drop.tip(tree, setdiff(tree$tip.label, s$tip)); o <- match(tr$tip.label, s$tip)
  y <- pic(s$asym_pair[o], tr); x <- pic(s$dNe_pair[o], tr)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  cat(sprintf("  %-9s n_pairs=%3d  slope %+.4f (p=%.3g)\n", cl, length(x), cf[1,1], cf[1,4]))
  out <- rbind(out, data.frame(version = "pgls_1row", clade = cl,
    n = length(x), slope = cf[1,1], p = cf[1,4]))
}

# (ii) two-row, pair-clustered SEs (non-phylogenetic sensitivity)
cat("\n(ii) two-row OLS with pair-clustered SEs, asym ~ dNe:\n")
cl_ex <- dv[!duplicated(dv$key), ]
for (cl in c("pooled", "fish", "mammalia", "aves")) {
  s <- if (cl == "pooled") dv else dv[tolower(dv$class) == cl |
        (cl == "fish" & tolower(dv$class) %in% FISH), ]
  if (nrow(s) < 25) next
  m <- lm(asym ~ dNe, s)
  # cluster-robust SE by pid (sandwich, df = n_clusters - 1)
  X <- model.matrix(m); e <- residuals(m)
  clus <- s$pid; ucl <- unique(clus)
  meat <- matrix(0, ncol(X), ncol(X))
  for (cc in ucl) {
    ii <- which(clus == cc)
    meat <- meat + t(X[ii, , drop = FALSE]) %*% (e[ii] %*% t(e[ii])) %*% X[ii, , drop = FALSE]
  }
  bread <- solve(t(X) %*% X)
  V <- bread %*% meat %*% bread
  G <- length(ucl)
  V <- V * G / (G - 1) * (nrow(s) - 1) / (nrow(s) - ncol(X) + 1)
  se <- sqrt(diag(V))
  tstat <- coef(m)[2] / se[2]
  pval <- 2 * pt(-abs(tstat), df = G - 1)
  cat(sprintf("  %-9s n_rows=%3d (%d pairs)  slope %+.4f (clust-SE %.4f, p=%.3g)\n",
              cl, nrow(s), G, coef(m)[2], se[2], pval))
  out <- rbind(out, data.frame(version = "ols_2row_clustered", clade = cl,
    n = nrow(s), slope = coef(m)[2], p = pval))
}

write.table(out, "results/vgp500/v1/swdef_audit/pairwise_asym_pgls.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nwrote swdef_audit/pairwise_asym_pgls.tsv\n")
