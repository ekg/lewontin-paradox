#!/usr/bin/env Rscript
# Choose an outgroup for every study species, restricted to assemblies that
# (a) belong to the VGP all-vs-all alignment set, so a FastGA PAF already
# exists, and (b) are present locally so we can read both sequences.
#
# Outgroup = nearest relative in the official VGP Phase 1 tree, excluding the
# species itself. Distance is reported so far pairs and saturated ones can be
# flagged rather than silently trusted.
#
# Usage: select_outgroups.R PAIRS.tsv AVAILABLE_ACCESSIONS.txt OUT.tsv
suppressPackageStartupMessages({ library(ape) })

args <- commandArgs(trailingOnly = TRUE)
pairs_file <- if (length(args) >= 1) args[1] else
  "/moosefs/erikg/vgp/pri_alt/results/pi_per_pair_qc.tsv"
avail_file <- if (length(args) >= 2) args[2] else "/tmp/have_pairs.txt"
out_file   <- if (length(args) >= 3) args[3] else
  "/moosefs/erikg/vgp/pri_alt/results/divergence_outgroups.tsv"
TREE <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"

p <- read.delim(pairs_file, sep = "\t", stringsAsFactors = FALSE)
p <- p[grepl("__", p$pair_id), ]
p$asm_a <- sub("__.*$", "", p$pair_id)
p$asm_b <- sub("^.*__", "", p$pair_id)
key <- function(s) {
  w <- strsplit(tolower(gsub("[()]", "", s)), "[ _]+")[[1]]
  paste(w[1], w[2], sep = "_")
}
p$key <- vapply(p$species, key, "")

avail <- readLines(avail_file)
avail <- avail[nzchar(avail)]

# one covered accession per species: whichever haplotype is in the all-vs-all set
cand <- list()
for (i in seq_len(nrow(p))) {
  for (a in c(p$asm_a[i], p$asm_b[i])) {
    if (a %in% avail) cand[[length(cand) + 1]] <- data.frame(key = p$key[i], asm = a,
                                                            species = p$species[i],
                                                            stringsAsFactors = FALSE)
  }
}
if (length(cand) == 0) stop("no study assembly is in the all-vs-all set")
cd <- do.call(rbind, cand)
cd <- cd[!duplicated(cd$key), ]
cat(sprintf("study species with an all-vs-all assembly: %d\n", nrow(cd)))

tre <- read.tree(TREE)
cd <- cd[cd$key %in% tre$tip.label, ]
keep <- intersect(tre$tip.label, cd$key)
tr <- drop.tip(tre, setdiff(tre$tip.label, keep))
cat(sprintf("of those, on the tree: %d\n", length(keep)))

D <- cophenetic(tr)
diag(D) <- Inf

# top-3 nearest candidates per species: the closest relative may have no usable
# cross-species alignment (FastGA emits an empty PAF when genomes do not align),
# so the driver needs somewhere to fall back to.
K <- 3
cand_mat <- t(apply(D, 1, function(row) order(row)[seq_len(K)]))
res <- data.frame(species = cd$species[match(keep, cd$key)],
                  key = keep,
                  asm_query = cd$asm[match(keep, cd$key)],
                  stringsAsFactors = FALSE)
for (i in seq_len(K)) {
  idx <- cand_mat[, i]
  res[[paste0("c", i, "_key")]]  <- colnames(D)[idx]
  res[[paste0("c", i, "_asm")]]  <- cd$asm[match(colnames(D)[idx], cd$key)]
  res[[paste0("c", i, "_dist")]] <- as.numeric(D[cbind(seq_len(nrow(D)), idx)])
}
# drop self-matches and duplicates
for (i in seq_len(K)) res <- res[res[[paste0("c", i, "_key")]] != res$key, ]
res <- res[!is.na(res$c1_asm) & res$asm_query != res$c1_asm, ]

cat(sprintf("outgroup rankings built: %d species x %d candidates\n", nrow(res), K))
cat(sprintf("  nearest candidate same genus: %d (%.0f%%)\n",
            sum(sub("_.*", "", res$key) == sub("_.*", "", res$c1_key)),
            100 * mean(sub("_.*", "", res$key) == sub("_.*", "", res$c1_key))))
cat("  nearest patristic distance:\n"); print(round(quantile(res$c1_dist, c(0, .1, .5, .9, 1)), 4))

ord <- c("species", "key", "asm_query",
         paste0("c", rep(seq_len(K), each = 3), c("_asm", "_key", "_dist")))
write.table(res[, ord], out_file, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("wrote %s\n", out_file))
