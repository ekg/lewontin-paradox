#!/usr/bin/env Rscript
# Stage 3: old (agent-filter) vs new (sweepga-ani) per-species pi comparison.
# old: results/vgp500/v1/variant_classes/all.tsv (validated pairs, both directions)
# new: /moosefs/erikg/vgp/pri_alt/results/variant_classes_sw11/all_sw11.tsv
old <- read.delim("results/vgp500/v1/variant_classes/all.tsv", stringsAsFactors=FALSE)
new <- read.delim("/moosefs/erikg/vgp/pri_alt/results/variant_classes_sw11/all_sw11.tsv", stringsAsFactors=FALSE)
o <- aggregate(cbind(pi=old$pi_snv) ~ old$species, FUN=mean); names(o) <- c("species","pi_old")
new$species <- NA
m <- match(new$target, old$asm_target)  # species via target accession (old table keyed per direction)
new$species <- old$species[match(paste(new$query, new$target), paste(old$asm_query, old$asm_target))]
n <- aggregate(cbind(pi=new$pi_snv) ~ new$species, FUN=function(x) mean(x, na.rm=TRUE)); names(n) <- c("species","pi_new")
j <- merge(o, n, by="species")
j$rel_diff <- (j$pi_new - j$pi_old) / j$pi_old
cat(sprintf("species joined: %d\n", nrow(j)))
cat(sprintf("rel diff: median %.4f, p10 %.4f, p90 %.4f\n", median(j$rel_diff), quantile(j$rel_diff,.1), quantile(j$rel_diff,.9)))
big <- j[abs(j$rel_diff) > 0.05, ]
big <- big[order(-abs(big$rel_diff)), ]
cat("\nspecies with |rel diff| > 5%:\n")
print(head(big, 25), row.names=FALSE, digits=4)
write.table(j, "/moosefs/erikg/vgp/pri_alt/results/variant_classes_sw11/pi_old_vs_new.tsv", sep="\t", quote=FALSE, row.names=FALSE)
