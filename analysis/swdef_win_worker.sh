#!/usr/bin/env bash
# One direction: 5 Mb windowed classes on a swdef PAF, aggregated to windows.
set -u
f="$1"; ROWS="$2"
W=/moosefs/erikg/lewontin-paradox/bin/window_classes
A=/moosefs/erikg/lewontin-paradox/analysis
b=$(basename "$f" .paf)
q=${b%%_vs_*}; t=${b##*_vs_}
fa() { for p in /moosefs/erikg/vgp/pri_alt/asm_alt/$1.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.genomic.fna.gz /moosefs/erikg/vgp/pri_alt/asm_ncbi/$1.genomic.fna /moosefs/erikg/vgp/pri_alt/asm_alt/$1.fna; do [ -f "$p" ] && { printf '%s' "$p"; return; }; done; }
qf=$(fa "$q"); tf=$(fa "$t")
[ -z "$qf" ] || [ -z "$tf" ] && { printf 'MISSING_FASTA\t%s\n' "$b" >> "${ROWS}/_missing.tsv"; exit 0; }
tmp=$(mktemp)
"$W" "$f" "$qf" "$tf" 5000000 "$tmp" 2>/dev/null || { printf 'WC_FAIL\t%s\n' "$b" >> "${ROWS}/_failures.tsv"; rm -f "$tmp"; exit 0; }
awk -f "$A/aggregate_windows.awk" "$tmp" | sort -k1,1 -k2,2n > "${ROWS}/${b}.win5"
rm -f "$tmp"
