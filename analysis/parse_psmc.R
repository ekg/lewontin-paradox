#!/usr/bin/env Rscript
# Parse a PSMC .psmc file into a Ne(t) table.
#
# Format (from psmc aux.c:71):
#   TR  <theta> <rho>            theta = 4*Ne*mu per site
#   MT  <max_t>                  largest time boundary in units of 2*N0
#   RS  <k> <t[k]> <lambda[k]> <rho> <sigma> <post_sigma>
#   PA  <pattern> <params...>
#
# lambda[k] is relative population size in interval k, so
#   Ne(k)   = lambda[k] * theta / (4*mu)
#   time(k) = t[k] * 2 * N0 generations,  N0 = theta / (4*mu)
# and calendar years follow by multiplying by the generation length.
#
# usage: parse_psmc.R file.psmc mu_per_site_per_gen gen_years label out.tsv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  cat("usage: parse_psmc.R file.psmc mu gen_years label out.tsv\n", file=stderr())
  quit(status = 2)
}
f <- args[1]; mu <- as.numeric(args[2]); g <- as.numeric(args[3])
label <- args[4]; out <- args[5]

lines <- readLines(f, warn = FALSE)
tr <- grep("^TR", lines, value = TRUE)
if (!length(tr)) { cat("no TR line in", f, "\n", file = stderr()); quit(status = 1) }
theta <- as.numeric(strsplit(tail(tr, 1), "\t")[[1]][2])

rs <- grep("^RS", lines, value = TRUE)
if (!length(rs)) { cat("no RS lines in", f, "\n", file = stderr()); quit(status = 1) }
m <- do.call(rbind, lapply(strsplit(rs, "\t"), function(x) as.numeric(x[2:4])))
colnames(m) <- c("k", "t", "lambda")
# keep only the final block: RS lines are emitted per interval for every EM
# iteration, so the last `length(unique(k))` rows are the converged estimates
nk <- length(unique(m[, "k"]))
if (nrow(m) > nk) m <- m[(nrow(m) - nk + 1):nrow(m), , drop = FALSE]

N0 <- theta / (4 * mu)
df <- data.frame(
  label = label,
  interval = m[, "k"],
  # end-of-interval time, converted to generations then to years
  years_before_present = m[, "t"] * 2 * N0 * g,
  Ne = m[, "lambda"] * N0,
  theta = theta, mu = mu, gen_years = g
)
write.table(df, out, sep = "\t", row.names = FALSE, quote = FALSE)
