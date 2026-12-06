#!/usr/bin/env Rscript
# Ne-vs-gBGC intensity test with clade pooling.
#
# The class labels in the primary dataset split single clades: ray-finned fish
# arrive as Actinopterygii / Teleostei / Chondrostei / Holostei / Actinopteri,
# reptiles as Reptilia / Squamata / Testudines, and the jawless and
# cartilaginous fishes appear as their own one- or two-species groups. With the
# unpooled labels the "clade" factor is a naming convention, not a phylogeny, and
# any per-clade regression is fitted on a handful of tips. This script pools the
# labels into five clades, verifies that every species is either analysed or
# explicitly excluded, and reports per-clade OLS, leverage-trimmed OLS and PGLS
# (independent contrasts) slopes of gBGC intensity on log10(Ne).
#
# Inputs (relative to the repo root):
#   results/vgp500/v1/ne_gccons.tsv        per-species pi_gc and Ne_gc
#   results/vgp500/v1/divergence_v2.tsv    per-species CpG-corrected asym_noncpg
#   /moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv  class labels
#   results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk              VGP species tree
# Output:
#   results/vgp500/v1/analysis_ne/per_clade.tsv
#     clade, n, ols_slope, ols_p, ols_ci_lo, ols_ci_hi, drop5_p, pgls_slope, pgls_p
#
# The interaction test lm(asym ~ log10(Ne) * clade) and the species
# reconciliation are printed to stdout (see results/vgp500/v1/analysis_ne/results.md).
#
# Usage: Rscript analysis/ne_clade_analysis.R

suppressPackageStartupMessages({ library(ape) })

ROOT   <- "."
TREE   <- file.path(ROOT, "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
NE     <- file.path(ROOT, "results/vgp500/v1/ne_gccons.tsv")
DIV    <- file.path(ROOT, "results/vgp500/v1/divergence_v2.tsv")
CLASS  <- "/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv"
OUTDIR <- file.path(ROOT, "results/vgp500/v1/analysis_ne")
OUT    <- file.path(OUTDIR, "per_clade.tsv")

# A clade is reported on its own only at this many species; below it the label is
# pooled. Elasmobranchii carries 9 species with data here, so it pools.
MIN_STANDALONE_N <- 25

CLADES <- c("fish", "mammalia", "aves", "amphibia", "reptilia")

# Class label -> pooled clade. Every label present in the dataset must appear
# either here or in EXCLUDED_CLASSES; the script stops otherwise.
CLADE_OF_CLASS <- c(
  actinopterygii = "fish", teleostei = "fish", chondrostei = "fish",
  holostei = "fish", actinopteri = "fish", holocephali = "fish",
  myxini = "fish", petromyzonti = "fish", elasmobranchii = "fish",
  reptilia = "reptilia", squamata = "reptilia", testudines = "reptilia",
  mammalia = "mammalia", aves = "aves", amphibia = "amphibia"
)
ELASMOBRANCHII <- "elasmobranchii"

# Invertebrate outgroups: neither a vertebrate clade nor part of the requested
# pooling, so they are excluded from the clade comparison and counted.
EXCLUDED_CLASSES <- c(ascidiacea = "invertebrate outgroup",
                      asteroidea = "invertebrate outgroup")

key_of <- function(s) {
  w <- strsplit(tolower(gsub("[()]", "", s)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_")
}

# ---- load ------------------------------------------------------------------
ne  <- read.delim(NE,  sep = "\t", stringsAsFactors = FALSE, quote = "")
div <- read.delim(DIV, sep = "\t", stringsAsFactors = FALSE, quote = "")
cls <- read.delim(CLASS, sep = "\t", stringsAsFactors = FALSE, quote = "")
tree <- read.tree(TREE)

ne$Ne   <- suppressWarnings(as.numeric(ne$Ne_gc))
div$asym <- suppressWarnings(as.numeric(div$asym_noncpg))
class_of <- setNames(tolower(cls$class), vapply(cls$species, key_of, ""))

d <- merge(data.frame(key = ne$key, Ne = ne$Ne),
           data.frame(key = div$key, asym = div$asym), by = "key")
d <- d[is.finite(d$Ne) & d$Ne > 0 & is.finite(d$asym), ]
d$class <- unname(class_of[d$key])
d <- d[!duplicated(d$key), ]

# ---- class label audit -----------------------------------------------------
no_class <- d[is.na(d$class), ]
d <- d[!is.na(d$class), ]

unknown <- setdiff(unique(d$class), c(names(CLADE_OF_CLASS), names(EXCLUDED_CLASSES)))
if (length(unknown) > 0)
  stop("unmapped class label(s): ", paste(unknown, collapse = ", "))

# elasmobranchii is kept separate only if it clears the minimum n
n_elasmo <- sum(d$class == ELASMOBRANCHII)
if (n_elasmo >= MIN_STANDALONE_N) {
  CLADE_OF_CLASS[[ELASMOBRANCHII]] <- ELASMOBRANCHII
  CLADES <- c(CLADES, ELASMOBRANCHII)
}
cat(sprintf("elasmobranchii: n=%d with data (threshold %d) -> %s\n", n_elasmo,
            MIN_STANDALONE_N,
            if (n_elasmo >= MIN_STANDALONE_N) "reported separately" else "pooled into fish"))

d$clade <- unname(CLADE_OF_CLASS[d$class])
excluded <- d[d$class %in% names(EXCLUDED_CLASSES), ]
d <- d[d$clade %in% CLADES, ]
d$x <- log10(d$Ne)
d <- d[order(d$clade, d$key), ]

# ---- reconcile: no species may vanish silently -----------------------------
if (anyDuplicated(d$key)) stop("duplicated species key in the analysis set")
if (!setequal(unique(d$clade), CLADES[CLADES %in% d$clade]))
  stop("clade factor does not match the declared clade set")
stopifnot(nrow(d) + nrow(excluded) + nrow(no_class) ==
            length(unique(c(d$key, excluded$key, no_class$key))))

cat("\n=== species reconciliation ===\n")
cat(sprintf("in ne_gccons.tsv                : %d\n", nrow(ne)))
cat(sprintf("in both ne and divergence_v2    : %d\n",
            nrow(merge(data.frame(key = ne$key), data.frame(key = div$key), by = "key"))))
cat(sprintf("no class match (excluded)       : %d\n", nrow(no_class)))
cat(sprintf("invertebrate class (excluded)   : %d\n", nrow(excluded)))
cat(sprintf("analysed                        : %d\n", nrow(d)))
cat(sprintf("  sum of per-clade n            : %d\n", sum(table(d$clade))))
if (nrow(no_class) > 0)
  cat("  no-class species:", paste(sort(no_class$key), collapse = ", "), "\n")
if (nrow(excluded) > 0)
  cat("  excluded invertebrate species:", paste(sort(excluded$key), collapse = ", "), "\n")

cat("\n=== class label -> clade ===\n")
print(table(class = d$class, clade = d$clade))

# ---- tree tips -------------------------------------------------------------
# Tip labels are the species name with underscores; 16 tips are trinomials
# (e.g. melospiza_melodia_melodia) while the species keys are binomials, so a
# key maps to its exact tip when present, else to the unique tip it prefixes.
map_tip <- function(k, tips) {
  if (k %in% tips) return(k)
  hit <- tips[startsWith(tips, paste0(k, "_"))]
  if (length(hit) == 1L) hit else NA_character_
}
d$tip <- vapply(d$key, map_tip, "", tips = tree$tip.label)
cat(sprintf("\ntree tips: %d | analysed species matched to a tip: %d\n",
            length(tree$tip.label), sum(!is.na(d$tip))))
if (anyNA(d$tip))
  cat("  unmatched tips:", paste(sort(d$key[is.na(d$tip)]), collapse = ", "), "\n")

# ---- per-clade fits --------------------------------------------------------
fit_clade <- function(s) {
  s <- s[order(s$key), ]
  list(n = nrow(s), s = s)
}

pgls_clade <- function(s) {
  s <- s[!is.na(s$tip), ]
  if (nrow(s) < 6) return(list(n = nrow(s), slope = NA_real_, p = NA_real_,
                               top1_share = NA_real_, drop5_p = NA_real_))
  tr <- drop.tip(tree, setdiff(tree$tip.label, s$tip))
  o  <- match(tr$tip.label, s$tip)
  y  <- pic(s$asym[o], tr)
  x  <- pic(s$x[o], tr)
  fit <- lm(y ~ x + 0)
  contrib <- (x * unname(coef(fit)[1]))^2
  drop <- order(contrib, decreasing = TRUE)[1:5]
  list(n = nrow(s), slope = unname(coef(fit)[1]),
       p = summary(fit)$coefficients[1, 4],
       top1_share = max(contrib) / sum(contrib),
       drop5_p = summary(lm(y[-drop] ~ x[-drop] + 0))$coefficients[1, 4])
}

rows <- list()
pgls_diag <- list()
for (cl in CLADES) {
  s <- d[d$clade == cl, ]
  if (nrow(s) == 0) next
  fit <- lm(asym ~ x, s)
  cf  <- summary(fit)$coefficients
  ci  <- tryCatch(confint(fit, "x")[1, ], error = function(e) c(NA_real_, NA_real_))
  # leverage: the 5 highest-hat species are removed and the slope refitted
  drop5_p <- NA_real_
  if (nrow(s) > 6) {
    drop <- order(hatvalues(fit), decreasing = TRUE)[1:5]
    drop5_p <- summary(lm(asym ~ x, s[-drop, ]))$coefficients[2, 4]
  }
  pg <- pgls_clade(s)
  rows[[cl]] <- data.frame(
    clade = cl, n = nrow(s),
    ols_slope = cf[2, 1], ols_p = cf[2, 4],
    ols_ci_lo = ci[1], ols_ci_hi = ci[2],
    drop5_p = drop5_p,
    pgls_slope = pg$slope, pgls_p = pg$p,
    stringsAsFactors = FALSE)
  pgls_diag[[cl]] <- data.frame(clade = cl, pgls_n = pg$n,
                                pgls_top1_share = pg$top1_share,
                                pgls_drop5_p = pg$drop5_p)
}

res <- do.call(rbind, rows)
diag <- do.call(rbind, pgls_diag)

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
write.table(res, OUT, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

cat("\n=== per clade: asym_noncpg ~ log10(Ne_gc) ===\n")
print(res[, c("clade", "n", "ols_slope", "ols_p", "drop5_p", "pgls_slope", "pgls_p")],
      digits = 4, row.names = FALSE)
cat("\nPGLS contrast diagnostics (top1_share = share of squared signal in the\n",
    "largest single contrast; pgls_drop5_p refits after removing the 5 contrasts\n",
    "with the largest squared contribution). A clade whose PGLS rests on one deep\n",
    "contrast is a between-lineage difference, not a within-clade trend:\n", sep = "")
print(diag, digits = 3, row.names = FALSE)

# ---- interaction test ------------------------------------------------------
d$clade <- factor(d$clade, levels = CLADES)
full <- lm(asym ~ x * clade, d)
reduced <- lm(asym ~ x + clade, d)
a <- anova(reduced, full)
inter_p <- a$`Pr(>F)`[2]

cat("\n=== interaction test: lm(asym ~ log10(Ne_gc) * clade) ===\n")
cat(sprintf("n = %d, clade levels = %s\n", nrow(d), paste(CLADES, collapse = ", ")))
print(anova(full), digits = 4)
cat(sprintf("interaction F(%d, %d) = %.3f, p = %.4g\n",
            a$Df[2], a$Res.Df[2], a$F[2], inter_p))

cat(sprintf("\nwrote %s\n", OUT))
