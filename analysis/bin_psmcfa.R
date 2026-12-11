#!/usr/bin/env Rscript
# Pack a .psmcfa into bins of <= TARGET bytes WITHOUT splitting any contig.
# A contig larger than TARGET becomes its own bin.
# Emits a manifest: binfile<TAB>n_bases  and writes bin files into outdir.
# usage: bin_psmcfa.R in.psmcfa outdir target_bytes prefix
a <- commandArgs(trailingOnly = TRUE)
inp <- a[1]; outdir <- a[2]; target <- as.numeric(a[3]); prefix <- a[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
con <- file(inp, "r"); on.exit(close(con))
hdr <- NULL; seqbuf <- character(0); bins <- list(); cur <- character(0); cur_n <- 0
flush_bin <- function() {
  if (length(cur) == 0) return(invisible())
  bins[[length(bins) + 1]] <<- list(lines = cur, n = cur_n)
  cur <<- character(0); cur_n <<- 0
}
repeat {
  ln <- readLines(con, n = 1, warn = FALSE)
  if (length(ln) == 0) break
  if (startsWith(ln, ">")) {
    if (!is.null(hdr)) {                      # close previous contig
      n <- sum(nchar(seqbuf))
      if (cur_n + n > target) flush_bin()
      cur <- c(cur, hdr, seqbuf); cur_n <- cur_n + n
      if (cur_n >= target) flush_bin()
    }
    hdr <- ln; seqbuf <- character(0)
  } else {
    seqbuf <- c(seqbuf, ln)
  }
}
if (!is.null(hdr)) {
  n <- sum(nchar(seqbuf))
  if (cur_n + n > target) flush_bin()
  cur <- c(cur, hdr, seqbuf); cur_n <- cur_n + n
}
flush_bin()
man <- file.path(outdir, paste0(prefix, "_manifest.tsv"))
cat("binfile\tn_bases\n", file = man)
for (i in seq_along(bins)) {
  f <- file.path(outdir, sprintf("%s_%05d.psmcfa", prefix, i))
  writeLines(bins[[i]]$lines, f)
  cat(sprintf("%s\t%d\n", f, bins[[i]]$n), file = man, append = TRUE)
}
cat(sprintf("wrote %d bins to %s\n", length(bins), man))
