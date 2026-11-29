#!/usr/bin/env Rscript
# PGLS (independent contrasts) on the official VGP Phase 1 species tree.
#
# Tree: ROADIES v1.1.16b from github.com/VGP/vgp-trees (123,141 gene trees
# sampled by ROADIES deep mode over the VGP Phase 1 data freeze; ASTRAL-Pro3
# constrained search; 581 tips; branch lengths in expected substitutions/site).
# Pruned to our species via vgp_tree_name_map.tsv (513/514 matched).
#
# Inputs (relative to repo root /moosefs/erikg/lewontin-paradox):
#   results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk
#   results/vgp500/v1/pgls/vgp_tree_name_map.tsv
#   /moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv
# Output:
#   results/vgp500/v1/pgls/pgls_vgptree_results.tsv
library(ape)

TREE <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
DATA <- "/moosefs/erikg/vgp/pri_alt/results/analysis_dataset_primary.tsv"
OUT  <- "results/vgp500/v1/pgls/pgls_vgptree_results.tsv"

tre2 <- read.tree(TREE)
d <- read.delim(DATA, sep = "\t", stringsAsFactors = FALSE)
d$sp <- tolower(gsub(" ", "_", sapply(strsplit(d$species, " \\("), `[`, 1)))
d$sp <- sub(" aff\\..*$| cf\\..*$", "", d$sp)
d <- d[d$sp %in% tre2$tip.label, ]
d <- d[!duplicated(d$sp), ]

get_mass <- function(x) {
  x <- gsub(",", "", as.character(x))
  mm <- regmatches(x, regexec("^([0-9.]+)(-([0-9.]+))?", x))
  if (length(mm[[1]]) > 1 && mm[[1]][2] != "") {
    lo <- as.numeric(mm[[1]][2])
    hi <- ifelse(is.na(as.numeric(mm[[1]][4])), lo, as.numeric(mm[[1]][4]))
    (lo + hi) / 2
  } else NA
}
d$logmass <- log10(sapply(d$body_mass_g, get_mass))
d$logmass <- ifelse(is.na(d$logmass), log10(sapply(d$myhrvold_body_mass_g, get_mass)), d$logmass)
d$lognc <- suppressWarnings(ifelse(!is.na(as.numeric(d$nc_value)), log10(as.numeric(d$nc_value)), NA))
d$logpi <- log10(as.numeric(d$pi_snv))
d$class <- tolower(d$class)

ic_run <- function(sub, xcol) {
  s <- sub[!is.na(sub[[xcol]]) & !is.na(s$logpi), ]
  if (nrow(s) < 8) return(c(n = nrow(s), slope = NA, p = NA))
  tr <- drop.tip(tre2, setdiff(tre2$tip.label, s$sp))
  or <- match(tr$tip.label, s$sp)
  fit <- lm(pic(s$logpi[or], tr) ~ pic(s[[xcol]][or], tr) + 0)
  c(n = nrow(s), slope = unname(coef(fit)[1]), p = summary(fit)$coefficients[1, 4])
}

res <- data.frame()
groups <- list(
  ALL          = d,
  aves         = d[d$class == "aves", ],
  mammalia     = d[d$class == "mammalia", ],
  elasmobranchii = d[d$class == "elasmobranchii", ],
  `ray-finned` = d[d$class %in% c("actinopterygii", "teleostei", "chondrostei", "holostei"), ],
  reptilia     = d[d$class %in% c("reptilia", "squamata", "testudines"), ],
  amphibia     = d[d$class == "amphibia", ]
)
for (g in names(groups)) {
  for (x in c("lognc", "logmass")) {
    r <- ic_run(groups[[g]], x)
    res <- rbind(res, data.frame(group = paste0(g, ":", x), n = r["n"],
                                 slope = signif(r["slope"], 4), p = signif(r["p"], 3)))
  }
}
print(res, row.names = FALSE)
write.table(res, OUT, sep = "\t", row.names = FALSE, quote = FALSE)
