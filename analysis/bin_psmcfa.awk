# Pack a .psmcfa into bins of <= target bases WITHOUT splitting any contig.
# A contig larger than target becomes its own bin.
# usage: awk -v target=N -v outdir=D -v prefix=P -f bin_psmcfa.awk in.psmcfa
BEGIN {
  man = outdir "/" prefix "_manifest.tsv"
  printf "binfile\tn_bases\n" > man
  nb = 0; cur_n = 0; hdr = ""; cs = 0; cn = 0
}
/^>/ {
  if (hdr != "") {                       # close the previous contig
    if (cur_n + cn > target) flush_bin()
    buf[++bn] = hdr
    for (i = 1; i <= cs; i++) buf[++bn] = seq[i]
    cur_n += cn
    if (cur_n >= target) flush_bin()
  }
  hdr = $0; cs = 0; cn = 0; delete seq; next
}
{ seq[++cs] = $0; cn += length($0) }
END {
  if (hdr != "") {
    if (cur_n + cn > target) flush_bin()
    buf[++bn] = hdr
    for (i = 1; i <= cs; i++) buf[++bn] = seq[i]
    cur_n += cn
  }
  flush_bin()
  close(man)
}
function flush_bin(   i, f) {
  if (bn == 0) return
  nb++
  f = sprintf("%s/%s_%05d.psmcfa", outdir, prefix, nb)
  for (i = 1; i <= bn; i++) print buf[i] > f
  close(f)
  printf "%s\t%d\n", f, cur_n >> man
  delete buf; bn = 0; cur_n = 0
}
